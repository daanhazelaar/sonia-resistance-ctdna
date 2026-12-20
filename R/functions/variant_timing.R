# =============================================================================
# Variant timing: detection power and sub-threshold support in the paired sample
# For a variant called at one timepoint only, the other sample's DRAGEN gVCF is
# used to obtain depth and non-reference reads at that position.
# =============================================================================

# TSO500 ctDNA v2 limit of detection (Illumina data sheet M-GL-02196 v6.0)
lod_snv   <- 0.002
lod_indel <- 0.005  # indels, MNVs and complex variants

lod_for_type <- function(varianttype) {
    ifelse(varianttype == "SNV", lod_snv, lod_indel)
}

# Parameters for the timing call
ccf_filter             <- 0.03  # minimum CCF for clonal relevance
min_alt_reads_primary  <- 3     # alt reads defining detection in the power model
power_threshold        <- 0.8   # power required to call absence in the other sample
min_subthreshold_reads <- 2     # reads needed to count as sub-threshold support
subthreshold_p         <- 0.01  # one-sided binomial p vs. sample background

detection_power <- function(depth, vaf, min_alt_reads) {
    1 - pbinom(min_alt_reads - 1, depth, vaf)
}

read_gvcf_positions <- function(sample_name, targets, gvcf_dir = "../tso500_data/runs") {
    path <- list.files(gvcf_dir, pattern = paste0("^", sample_name, "\\.hard-filtered\\.gvcf$"),
                       recursive = TRUE, full.names = TRUE)
    stopifnot(length(path) == 1)

    records <- readr::read_tsv(
        path,
        comment   = "#",
        col_names = c("chromosome", "pos", "id", "ref", "alt", "qual", "filter",
                      "info", "format", "sample"),
        col_types = readr::cols(.default = "c", pos = "i"),
        progress  = FALSE
    ) |>
        filter(chromosome %in% unique(targets$chromosome)) |>
        mutate(end = coalesce(as.integer(stringr::str_match(info, "END=([0-9]+)")[, 2]), pos))

    # Background non-reference read rate over reference records (depth >= 100)
    reference_counts <- records |>
        filter(alt == "<NON_REF>", stringr::str_starts(format, "GT:AD:DP")) |>
        mutate(
            ad_alt = as.integer(stringr::str_match(sample, "^[^:]+:[0-9]+,([0-9]+):")[, 2]),
            dp     = as.integer(stringr::str_match(sample, "^[^:]+:[^:]+:([0-9]+)")[, 2])
        ) |>
        filter(dp >= 100)
    background_rate <- sum(reference_counts$ad_alt) / sum(reference_counts$dp)

    targets |>
        inner_join(records, by = join_by(chromosome, between(position, pos, end))) |>
        # a position can be covered by a variant record and a reference block;
        # prefer the variant record
        arrange(positionComplete, alt == "<NON_REF>") |>
        distinct(positionComplete, .keep_all = TRUE) |>
        rowwise() |>
        mutate(
            format_keys     = list(strsplit(format, ":")[[1]]),
            format_values   = list(strsplit(sample, ":")[[1]]),
            dp_other        = as.integer(format_values[match("DP", format_keys)]),
            ad              = list(as.integer(strsplit(format_values[match("AD", format_keys)], ",")[[1]])),
            alt_reads_other = ifelse(length(ad) > 1, sum(ad[-1]), 0L),
            record_type     = ifelse(alt == "<NON_REF>", "reference block", "variant record"),
            filter_other    = filter
        ) |>
        ungroup() |>
        select(positionComplete, dp_other, alt_reads_other, record_type, filter_other,
               gvcf_alt = alt) |>
        mutate(background_rate_other = background_rate)
}

# The gVCFs are not part of the Zenodo deposit; the positions needed are shipped
# as data/gvcf_single_timepoint_positions.rds, so the gVCFs are only read when
# that cache is missing positions.
# Look up gVCF evidence for `targets` (sample_other, chromosome, position,
# positionComplete), reading only samples/positions missing from the cache.
lookup_gvcf_positions <- function(targets, cache = "data/gvcf_single_timepoint_positions.rds") {
    cached <- if (file.exists(cache)) readRDS(cache) else NULL
    missing <- targets
    if (!is.null(cached)) {
        missing <- targets |> anti_join(cached, by = join_by(sample_other, positionComplete))
    }
    if (nrow(missing) > 0) {
        new_positions <- missing |>
            group_by(sample_other) |>
            group_modify(\(t, key) read_gvcf_positions(key$sample_other, t)) |>
            ungroup()
        # keep positions without a gVCF record as NA so they are not re-read
        new_positions <- missing |>
            distinct(sample_other, positionComplete) |>
            left_join(new_positions, by = join_by(sample_other, positionComplete))
        cached <- bind_rows(cached, new_positions)
        saveRDS(cached, cache)
    }
    cached |> semi_join(targets, by = join_by(sample_other, positionComplete))
}

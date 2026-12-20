[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20796755.svg)](https://doi.org/10.5281/zenodo.20796755)

This repository contains all code necessary to reproduce the analyses and figures presented in the manuscript:

**Paired High Tumor Fraction ctDNA Analysis of Genomic Alterations at Progression on First-Line Aromatase Inhibitor With or Without CDK4/6 Inhibitor in Advanced Breast Cancer**

All data necessary can be found on: https://zenodo.org/records/20185908

## Usage

Download the data from Zenodo into a `data/` directory at the repository root, then knit the `R/*.Rmd` notebooks. `R/load_and_process_data.R` is sourced by each notebook to load and process the input data.

## Notebooks

| Notebook | Content |
|---|---|
| `clinical_survival_analysis.Rmd` | Cohort characteristics and survival |
| `fastseq_results.Rmd` | mFast-SeqS aneuploidy scores and cohort selection |
| `ichorCNA_copy_number_analysis.Rmd` | Chromosome-level copy number (sWGS) |
| `compare_within_arm.Rmd` | Baseline vs progression within each arm |
| `compare_arms.Rmd` | Between-arm comparisons, RB1 events, focal copy number |
| `cohort_oncoprints.Rmd` | Cohort-wide oncoprints and per-patient classification |
| `esr1_alterations.Rmd` | ESR1 variants, read-level phasing and subclonality model |
| `fragmentomics.Rmd` | Griffin nucleosome profiling and ER status prediction |
| `mutational_signatures.Rmd` | Mutational signatures with bootstrap uncertainty |
| `variant_calling_thresholds.Rmd` | Limit of detection and CCF filter |
| `acquired_variant_robustness.Rmd` | Detection power and robustness of acquired/lost calls |
| `tumor_fraction_detection.Rmd` | ESR1/RB1 detection versus tumor fraction; cohort vs SONIA population |

Variant filtering and timing parameters are defined in `R/functions/variant_timing.R`.


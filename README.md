# GFI1-36N in patients with solid tumours: analysis code

Statistical analyses for the manuscript "Prevalence of the GFI1-36N single nucleotide
polymorphism in patients with solid tumors".

Primary data processing (alignment, variant calling, signature fitting, HRD, MSI) was
performed with [MIRACUM-Pipe](https://github.com/AG-Boerries/MIRACUM-Pipe) and is not
part of this repository.

## Scripts

| Script | Analysis | Output |
|---|---|---|
| `R/00_prepare_data.R` | De-identification (needs internal files; documentation only) | `data/Table_S_deidentified.xlsx` |
| `R/01_signatures.R` | Mutational signatures: FDR, stratified permutation, leave-one-carrier-out | tables and figures |
| `R/02_biomarkers.R` | TMB, HRD score, BRCAness | table |
| `R/03_adjusted_models.R` | Linear models adjusted for tumour type | table |
| `R/04_pathways_msi.R` | Hallmark gene sets and MSI status | table |
| `R/05_pathways_adjusted.R` | Firth regression adjusted for TMB and tumour type | table |
| `R/06_clinical_fdr.R` | FDR adjustment of the baseline comparisons (aggregate p-values) | table |

## Run

From the repository root:

```sh
Rscript run_all.R
```

R packages: tidyverse, openxlsx, WriteXLS (requires Perl), patchwork, logistf, msigdf
(org.Hs.eg.db and AnnotationDbi if `msigdf` provides no gene symbols).
Versions used are written to `results/sessionInfo.txt`.

## Reproducibility

The rows of the de-identified table are in random order. Cohort-wide Monte Carlo
permutation p-values can therefore differ slightly from a run on the original row order.

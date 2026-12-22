# Run all analyses from the repository root
dir.create("results", showWarnings = FALSE)
dir.create("plots", showWarnings = FALSE)

scripts <- c("R/01_signatures.R", "R/02_biomarkers.R", "R/03_adjusted_models.R",
             "R/04_pathways_msi.R", "R/05_pathways_adjusted.R", "R/06_clinical_fdr.R")

# each script runs in its own environment
for (s in scripts) {
    message("Running ", s)
    source(s, local = new.env(), echo = FALSE)
}

writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")

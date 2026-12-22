# BH adjustment of the baseline comparisons (aggregate p-values from Table 1)
source("R/utils.R")

tab_clin <- tribble(
    ~variable,                 ~p,
    "Metastatic disease",      1,
    "History of radiation",    0.502,
    "Lines of therapy",        0.238,
    "Age",                     0.063,
    "BMI",                     0.154,
    "ECOG",                    0.354,
    "TMB",                     0.090,
    "HRD score",               0.190,
    "Leukocytes",              0.253,
    "Thrombocytes",            0.067,
    "Creatinine",              0.0052,
    "LDH",                     0.532,
    "CRP",                     0.352,
    "Coronary artery disease", 0.563,
    "Liver cirrhosis",         1,
    "Hypertension",            0.733,
    "Diabetes mellitus",       0.805
) |>
    dplyr::mutate(q = p.adjust(p, method = "BH")) |>
    dplyr::arrange(p)

write_table(tab_clin, "Table1_GFI1_adjusted.xlsx", sheets = "Table1")

# TMB, HRD score and BRCAness by carrier status
source("R/utils.R")

tab_bio <- load_data() |>
    dplyr::select(group, TMB, HRD_score, BRCAness) |>
    pivot_longer(-group, names_to = "biomarker") |>
    tidyr::drop_na(value) |>
    dplyr::group_by(biomarker) |>
    dplyr::mutate(p = wilcox.test(value ~ group, exact = FALSE)$p.value) |>
    dplyr::group_by(biomarker, p, group) |>
    dplyr::summarise(n = dplyr::n(),
                     mean = mean(value),
                     median = median(value),
                     q25 = quantile(value, 0.25),
                     q75 = quantile(value, 0.75),
                     detected = sum(value > 0),
                     .groups = "drop") |>
    pivot_wider(names_from = group, values_from = c(n, mean, median, q25, q75, detected)) |>
    dplyr::mutate(q = p.adjust(p, "BH"))

write_table(tab_bio, "Table_S_biomarkers.xlsx")

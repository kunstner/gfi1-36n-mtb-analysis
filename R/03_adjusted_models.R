# Linear models (rank-based inverse normal transformed outcomes)
source("R/utils.R")

dat <- load_data()

fit_outcome <- function(outcome) {
    d <- dat |>
        dplyr::mutate(y = .data[[outcome]]) |>
        tidyr::drop_na(y, Entity) |>
        dplyr::mutate(y = qnorm((rank(y) - 0.5) / dplyr::n()))

    c(unadjusted = "y ~ carrier",
      tumor_type = "y ~ carrier + Entity") |>
        imap(\(f, name) {
            m <- lm(as.formula(f), data = d)
            ci <- confint(m)["carrierTRUE", ]
            tibble(outcome = outcome, model = name,
                   n = nobs(m), n_carriers = sum(d$carrier),
                   beta = coef(m)[["carrierTRUE"]],
                   ci_low = ci[[1]], ci_high = ci[[2]],
                   p = coef(summary(m))["carrierTRUE", "Pr(>|t|)"])
        }) |>
        list_rbind()
}

tab_adj <- c("TMB", "HRD_score", "BRCAness") |>
    map(fit_outcome) |>
    list_rbind() |>
    dplyr::group_by(model) |>
    dplyr::mutate(q = p.adjust(p, "BH")) |>
    dplyr::ungroup()

write_table(tab_adj, "Table_S_adjusted_models.xlsx")

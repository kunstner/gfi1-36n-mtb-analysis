# Firth logistic regression adjusted for TMB and tumour type
source("R/utils.R")
library(logistf)

hm <- load_data()
sets <- hallmarks_long(hm)

dat <- hm |>
    dplyr::mutate(carrier = as.integer(carrier),
                  log_tmb = log1p(TMB)) |>
    tidyr::drop_na(log_tmb, Entity)

# only gene sets enriched in at least 5 patients
test_sets <- sets |>
    dplyr::filter(pid %in% dat$pid) |>
    dplyr::count(HALLMARKS) |>
    dplyr::filter(n >= 5) |>
    dplyr::pull(HALLMARKS)

tab_tmb <- test_sets |>
    map(\(s) {
        d <- dat |>
            dplyr::mutate(hit = as.integer(pid %in% sets$pid[sets$HALLMARKS == s]))
        m <- logistf(hit ~ carrier + log_tmb + Entity, data = d)
        tibble(set = s, n = nrow(d), n_hit = sum(d$hit),
               OR = exp(coef(m)[["carrier"]]),
               ci_low = exp(m$ci.lower[["carrier"]]),
               ci_high = exp(m$ci.upper[["carrier"]]),
               p = m$prob[["carrier"]])
    }) |>
    list_rbind() |>
    dplyr::mutate(q = p.adjust(p, "BH"))

write_table(tab_tmb, "Table_S_pathways_TMB_adjusted.xlsx")

# Mutational signatures
# 1) all signatures with BH-FDR  2) permutation within tumour types  3) leave-one-carrier-out
source("R/utils.R")
library(patchwork)

# Settings ----
B      <- 100000         # permutations (main analysis)
B_LOO  <- 10000          # permutations (leave-one-carrier-out)
set.seed(20261222)

df_gfi1 <- load_data()

# Returns patient x signature matrix plus carrier status and stratum
prep <- function(df, stratum = NULL) {
    d <- df |>
        dplyr::filter(!is.na(GFI1_S36N_Germline))

    # NOTE: patients without signature data are excluded, not set to 0
    message("Excluded without signature data: ", sum(is.na(d$SomSignature)))

    d <- d |>
        dplyr::filter(!is.na(SomSignature)) |>
        dplyr::mutate(
            pid     = dplyr::row_number(),   # one row = one sample, as before
            mut     = toupper(GFI1_S36N_Germline) %in% c("TRUE", "MUT"),
            stratum = if (is.null(stratum)) "all" else dplyr::coalesce(as.character(.data[[stratum]]), "unknown")
        )

    long <- d |>
        dplyr::select(pid, SomSignature, SomSignature_Percentage) |>
        dplyr::mutate(dplyr::across(-pid, \(x) str_remove_all(as.character(x), "c\\(|\\)|\"| "))) |>
        separate_longer_delim(c(SomSignature, SomSignature_Percentage), delim = ",") |>
        dplyr::filter(str_starts(SomSignature, "AC")) |>
        dplyr::mutate(perc = as.numeric(SomSignature_Percentage))

    wide <- crossing(pid = d$pid, SomSignature = unique(long$SomSignature)) |>
        dplyr::left_join(long |> dplyr::select(pid, SomSignature, perc), by = c("pid", "SomSignature")) |>
        replace_na(list(perc = 0)) |>
        pivot_wider(names_from = SomSignature, values_from = perc)

    meta <- d |> dplyr::select(pid, mut, stratum)
    X <- wide[match(meta$pid, wide$pid), -1] |> as.matrix()
    X <- X[, colSums(X) > 0, drop = FALSE]

    list(meta = meta, X = X)
}

analyses <- c(
    list(Cohort = prep(df_gfi1, stratum = "Entity")),
    map(subgroups(df_gfi1), \(d) prep(d))
)

# Statistics ----

# Stratified rank-sum permutation test (van Elteren weights);
# labels are only shuffled within tumour types.
# Exact enumeration for single-entity analyses whenever feasible.
perm_test <- function(X, mut, stratum, B) {
    n_h <- ave(seq_along(stratum), stratum, FUN = length)
    S <- apply(X, 2, \(x) (ave(x, stratum, FUN = rank) - (n_h + 1) / 2) / (n_h + 1))
    obs <- colSums(S[mut, , drop = FALSE])
    exact <- dplyr::n_distinct(stratum) == 1 && choose(nrow(X), sum(mut)) <= B

    if (exact) {
        null <- combn(nrow(X), sum(mut), \(i) colSums(S[i, , drop = FALSE]))
    } else {
        idx <- split(seq_along(stratum), stratum)
        k <- map_int(idx, \(i) sum(mut[i]))
        null <- replicate(B, {
            perm <- unlist(map2(idx, k, \(i, k) i[sample.int(length(i), k)]))
            colSums(S[perm, , drop = FALSE])
        })
    }
    null <- matrix(null, nrow = ncol(X))
    hits <- rowSums(abs(null) >= abs(obs) - 1e-9)

    if (exact) hits / ncol(null) else (hits + 1) / (B + 1)
}

# Cliff's delta (Mut vs. WT), pooled over tumour types by number of Mut-WT pairs
strat_delta <- function(X, mut, stratum) {
    parts <- split(seq_along(stratum), stratum) |>
        keep(\(i) any(mut[i]) && any(!mut[i])) |>
        map(\(i) {
            n1 <- sum(mut[i])
            n0 <- sum(!mut[i])
            R <- matrix(apply(X[i, , drop = FALSE], 2, rank), nrow = length(i))
            list(num = 2 * (colSums(R[mut[i], , drop = FALSE]) - n1 * (n1 + 1) / 2) - n1 * n0,
                 den = n1 * n0)
        })
    reduce(map(parts, "num"), `+`) / sum(map_dbl(parts, "den"))
}

analyse <- function(a, B) {
    X <- a$X
    mut <- a$meta$mut
    stratum <- a$meta$stratum
    informative <- ave(!mut, stratum, FUN = any) == 1

    tibble(
        signature         = colnames(X),
        n_mut             = sum(mut),
        n_wt              = sum(!mut),
        n_mut_informative = sum(mut & informative),
        positive_mut      = colSums(X[mut, , drop = FALSE] > 0),
        positive_wt       = colSums(X[!mut, , drop = FALSE] > 0),
        mean_mut          = colMeans(X[mut, , drop = FALSE]),
        mean_wt           = colMeans(X[!mut, , drop = FALSE]),
        median_mut        = apply(X[mut, , drop = FALSE], 2, median),
        median_wt         = apply(X[!mut, , drop = FALSE], 2, median),
        cliffs_delta      = strat_delta(X, mut, stratum),
        p_wilcox          = apply(X, 2, \(x) wilcox.test(x[mut], x[!mut], exact = FALSE)$p.value),
        p_perm            = perm_test(X, mut, stratum, B)
    ) |>
        dplyr::mutate(q_perm = p.adjust(p_perm, method = "BH"))
}

# Complete results ----
res <- analyses |>
    map(\(a) analyse(a, B)) |>
    list_rbind(names_to = "analysis") |>
    dplyr::mutate(q_perm_global = p.adjust(p_perm, method = "BH")) |>
    dplyr::group_by(analysis) |>
    dplyr::mutate(q_wilcox = p.adjust(p_wilcox, method = "BH")) |>
    dplyr::ungroup()

# Leave-one-carrier-out ----
loo <- analyses |>
    map(\(a) {
        # needs at least 2 carriers, otherwise no carrier is left
        carriers <- if (sum(a$meta$mut) > 1) which(a$meta$mut) else integer(0)
        carriers |>
            imap(\(row, j) {
                sub <- list(meta = a$meta[-row, ], X = a$X[-row, , drop = FALSE])
                analyse(sub, B_LOO) |>
                    dplyr::mutate(removed = paste0("carrier_", j))
            }) |>
            list_rbind()
    }) |>
    list_rbind(names_to = "analysis")

loo_summary <- loo |>
    dplyr::left_join(res |> dplyr::select(analysis, signature, delta_full = cliffs_delta),
                     by = c("analysis", "signature")) |>
    dplyr::group_by(analysis, signature) |>
    dplyr::summarise(
        runs             = dplyr::n(),
        delta_min        = min(cliffs_delta),
        delta_max        = max(cliffs_delta),
        p_min            = min(p_perm),
        p_max            = max(p_perm),
        q_max            = max(q_perm),
        runs_p_below_05  = sum(p_perm < 0.05),
        direction_stable = all(sign(cliffs_delta) == sign(delta_full)),
        most_influential = removed[which.max(abs(cliffs_delta - delta_full))],
        .groups = "drop"
    )

res_full <- res |>
    dplyr::left_join(loo_summary, by = c("analysis", "signature")) |>
    dplyr::arrange(analysis, p_perm)

composition <- analyses |>
    map(\(a) dplyr::count(a$meta, stratum, group = dplyr::if_else(mut, "Mut", "WT"))) |>
    list_rbind(names_to = "analysis") |>
    pivot_wider(names_from = group, values_from = n, values_fill = 0)

# Export ----
WriteXLS(
    list(as.data.frame(res_full), as.data.frame(loo), as.data.frame(composition)),
    ExcelFileName = "results/Table_S_GFI1_signatures.xlsx",
    SheetNames = c("all_signatures", "leave_one_carrier_out", "composition"),
    BoldHeaderRow = TRUE, AdjWidth = TRUE, FreezeRow = 1
)

res_full |>
    dplyr::select(analysis, signature, cliffs_delta, p_perm, q_perm, q_perm_global,
                  p_max, direction_stable) |>
    dplyr::filter(p_perm < 0.05) |>
    print(n = Inf)

# Supplementary figure: all signatures ----
p_all <- res_full |>
    dplyr::mutate(
        signature = factor(signature, levels = rev(str_sort(unique(signature), numeric = TRUE))),
        analysis  = factor(analysis, levels = names(analyses)),
        FDR       = dplyr::if_else(q_perm < 0.05, "q < 0.05", "q >= 0.05")
    ) |>
    ggplot(aes(x = cliffs_delta, y = signature)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
    geom_linerange(aes(xmin = delta_min, xmax = delta_max), colour = "grey40") +
    geom_point(aes(colour = FDR, size = -log10(p_perm))) +
    facet_wrap(~analysis, nrow = 1) +
    scale_colour_manual(values = c("q < 0.05" = "firebrick", "q >= 0.05" = "grey50")) +
    labs(x = "Cliff's delta (Mut vs. WT), bar = leave-one-carrier-out range",
         y = NULL, size = expression(-log[10](p[perm]))) +
    theme_bw()

ggsave("plots/Figure_S_MTB_Signatures_all.pdf", p_all, height = 10, width = 14)

# Revised Figure 5 ----
plot_panel <- function(name, signatures, title) {
    a <- analyses[[name]]
    signatures <- intersect(signatures, colnames(a$X))

    d <- as_tibble(a$X[, signatures, drop = FALSE]) |>
        dplyr::mutate(group = dplyr::if_else(a$meta$mut, "Mut", "WT")) |>
        pivot_longer(-group, names_to = "signature", values_to = "perc")

    lab <- res |>
        dplyr::filter(analysis == name, signature %in% signatures) |>
        dplyr::mutate(label = sprintf("p = %.2g\nq = %.2g", p_perm, q_perm))

    ggplot(d, aes(x = group, y = perc)) +
        geom_violin(aes(fill = group), scale = "width", trim = TRUE) +
        geom_boxplot(width = 0.15, outlier.shape = NA) +
        geom_jitter(width = 0.1, height = 0, size = 0.3, colour = "grey25") +
        geom_text(data = lab, aes(x = 1.5, y = 110, label = label), size = 3) +
        facet_wrap(~signature, nrow = 1) +
        scale_fill_manual(values = c(Mut = "#1F78B4BF", WT = "#BFBFBFBF")) +
        scale_y_continuous(limits = c(0, 118), breaks = seq(0, 100, 25)) +
        labs(title = sprintf("%s (Mut n = %d, WT n = %d)", title, sum(a$meta$mut), sum(!a$meta$mut)),
             x = NULL, y = "Estimated contribution") +
        theme_classic() +
        theme(legend.position = "none")
}

p_fig5 <- plot_panel("Cohort", c("AC1", "AC20", "AC26", "AC4"), "Cohort") +
    plot_panel("NET", c("AC24", "AC26", "AC7"), "NET") +
    plot_panel("Sarcoma", c("AC1", "AC20"), "Sarcoma") +
    plot_layout(widths = c(4, 3, 2)) +
    plot_annotation(tag_levels = "A")

ggsave("plots/Figure_MTB_SomaticSignatures_revised.pdf", p_fig5, height = 6, width = 18)

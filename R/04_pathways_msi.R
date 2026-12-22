# Hallmark gene sets and MSI status by carrier status
source("R/utils.R")
library(msigdf)

hm <- load_data() |>
    dplyr::mutate(
        msi_raw    = str_to_upper(str_trim(as.character(MSI))),
        msi_status = dplyr::case_when(
            str_detect(msi_raw, "MSS|NON|^STABLE") ~ "MSS",
            str_detect(msi_raw, "MSI|INSTAB")      ~ "MSI"
        )
    )

sets <- hallmarks_long(hm)

groups <- c(list(Cohort = hm), subgroups(hm))

# Hallmarks ----
test_set <- function(set, d, stratify) {
    x <- factor(d$pid %in% sets$pid[sets$HALLMARKS == set], levels = c(TRUE, FALSE))
    f <- fisher.test(table(d$group, x))

    m <- NULL
    if (stratify) {
        keep <- d$Entity %in% names(which(table(d$Entity) > 1))
        m <- mantelhaen.test(d$group[keep], x[keep], factor(d$Entity[keep]))
    }

    tibble(set = set,
           n_36N = sum(d$group == "36N"), hit_36N = sum(x == TRUE & d$group == "36N"),
           n_36S = sum(d$group == "36S"), hit_36S = sum(x == TRUE & d$group == "36S"),
           OR = unname(f$estimate), ci_low = f$conf.int[1], ci_high = f$conf.int[2],
           p_fisher = f$p.value,
           OR_stratified = if (stratify) unname(m$estimate) else NA_real_,
           p_stratified = if (stratify) m$p.value else NA_real_)
}

tab_pw <- groups |>
    imap(\(d, name) {
        sort(unique(sets$HALLMARKS)) |>
            map(\(s) test_set(s, d, name == "Cohort")) |>
            list_rbind() |>
            dplyr::mutate(q_fisher = p.adjust(p_fisher, "BH"),
                          q_stratified = p.adjust(p_stratified, "BH"))
    }) |>
    list_rbind(names_to = "analysis")

# MSI status ----
tab_msi <- groups |>
    imap(\(d, name) {
        d <- d |> dplyr::filter(!is.na(msi_status))
        tab <- table(d$group, factor(d$msi_status, levels = c("MSI", "MSS")))
        p_fisher <- if (all(rowSums(tab) > 0)) fisher.test(tab)$p.value else NA_real_

        d |>
            dplyr::group_by(group) |>
            dplyr::summarise(n = dplyr::n(), msi_high = sum(msi_status == "MSI")) |>
            dplyr::mutate(analysis = name, p_fisher = p_fisher, .before = 1)
    }) |>
    list_rbind()

# Referenzgene (msigdf) ----
hallmarks <- msigdf.human |>
    dplyr::filter(str_starts(geneset, "HALLMARK_"))

if (!"symbol" %in% colnames(hallmarks)) {
    hallmarks <- hallmarks |>
        dplyr::mutate(symbol = unname(AnnotationDbi::mapIds(
            org.Hs.eg.db::org.Hs.eg.db, keys = as.character(entrez),
            column = "SYMBOL", keytype = "ENTREZID")))
}

genes <- hallmarks |>
    dplyr::distinct(geneset, symbol) |>
    dplyr::group_by(geneset) |>
    dplyr::summarise(n_genes = dplyr::n(), genes = str_c(sort(symbol), collapse = ";"))

# Export ----
write_table(list(tab_pw, tab_msi, genes), "Table_S_pathways_MSI.xlsx",
            sheets = c("hallmarks", "MSI_status", "gene_sets"))

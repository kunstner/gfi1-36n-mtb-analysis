# Shared helpers
library(tidyverse)
library(openxlsx)
library(WriteXLS)

DATAFILE <- "data/Table_S_deidentified.xlsx"

dir.create("results", showWarnings = FALSE)
dir.create("plots", showWarnings = FALSE)

is_true <- function(x) toupper(as.character(x)) %in% c("TRUE", "MUT")

load_data <- function(file = DATAFILE) {
    read.xlsx(file) |>
        dplyr::filter(!is.na(GFI1_S36N_Germline)) |>
        dplyr::mutate(
            pid     = dplyr::row_number(),
            carrier = is_true(GFI1_S36N_Germline),
            group   = factor(if_else(carrier, "36N", "36S"), levels = c("36N", "36S")),
            dplyr::across(c(TMB, HRD_score), \(x) parse_number(as.character(x))),
            # values reported as "<1%" are set to 0
            BRCAness = if_else(str_detect(as.character(BRCAness), "<"), 0,
                               parse_number(as.character(BRCAness)))
        )
}

subgroups <- function(df) {
    c(NET = "in_NET", Sarcoma = "in_Sarcoma", Lung = "in_Lung") |>
        map(\(col) df |> dplyr::filter(is_true(.data[[col]])))
}

hallmarks_long <- function(df) {
    df |>
        dplyr::select(pid, HALLMARKS) |>
        separate_longer_delim(HALLMARKS, delim = ",") |>
        dplyr::mutate(HALLMARKS = str_remove_all(HALLMARKS, "c\\(|\\)|\"| ")) |>
        dplyr::filter(str_starts(HALLMARKS, "HALLMARK_")) |>
        dplyr::distinct(pid, HALLMARKS)
}

write_table <- function(x, file, sheets = "results") {
    if (is.data.frame(x)) x <- list(x)
    WriteXLS(map(x, as.data.frame), ExcelFileName = file.path("results", file),
             SheetNames = sheets, BoldHeaderRow = TRUE, AdjWidth = TRUE, FreezeRow = 1)
}

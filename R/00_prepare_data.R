# Create the de-identified analysis table from internal files.
# The input files are NOT part of this repository.
source("R/utils.R")

INFILE     <- "../data/GFI1/data_gfi1_germ_HALLMARK.xlsx"
INFILE_ENT <- "../data/GFI1/Kopie von MTB_ GFI136N _NET_SARCOMA_LUNG.xlsx"

df_gfi1 <- read.xlsx(INFILE) |>
    dplyr::mutate(PatientID = str_trim(as.character(PatientID)))

dat_ENT <- c(NET = 1, Sarcoma = 2, Lung = 3) |>
    map(\(i) read.xlsx(INFILE_ENT, sheet = i) |>
            dplyr::filter(!is.na(ID)) |>
            dplyr::mutate(PatientID = str_trim(as.character(ID))))

# Consistency check: subgroup sheets and main table must agree
norm <- function(x) str_remove_all(as.character(x), "c\\(|\\)|\"| ")
cols <- c("GFI1_S36N_Germline", "SomSignature", "SomSignature_Percentage")

mismatch <- dat_ENT |>
    map(\(d) d |> dplyr::select(PatientID, dplyr::all_of(cols))) |>
    list_rbind(names_to = "sheet") |>
    dplyr::mutate(dplyr::across(dplyr::all_of(cols), norm)) |>
    dplyr::left_join(df_gfi1 |>
                         dplyr::select(PatientID, dplyr::all_of(cols)) |>
                         dplyr::mutate(dplyr::across(dplyr::all_of(cols), norm)),
                     by = "PatientID", suffix = c("_sheet", "_main")) |>
    dplyr::filter(
        !coalesce(GFI1_S36N_Germline_sheet == GFI1_S36N_Germline_main, FALSE) |
        coalesce(SomSignature_sheet, "-") != coalesce(SomSignature_main, "-") |
        coalesce(SomSignature_Percentage_sheet, "-") != coalesce(SomSignature_Percentage_main, "-")
    )

if (nrow(mismatch) > 0) {
    print(mismatch)
    stop("Subgroup sheets and main table differ; resolve before exporting.")
}

# Broad tumour type: first matching sheet, otherwise "Other"
entity_map <- dat_ENT |>
    map(\(d) d |> dplyr::select(PatientID)) |>
    list_rbind(names_to = "Entity") |>
    dplyr::distinct(PatientID, .keep_all = TRUE)

# No seed on purpose: the random row order must not be reproducible
deid <- df_gfi1 |>
    dplyr::left_join(entity_map, by = "PatientID") |>
    dplyr::mutate(Entity     = dplyr::coalesce(Entity, "Other"),
                  in_NET     = PatientID %in% dat_ENT$NET$PatientID,
                  in_Sarcoma = PatientID %in% dat_ENT$Sarcoma$PatientID,
                  in_Lung    = PatientID %in% dat_ENT$Lung$PatientID) |>
    dplyr::slice_sample(prop = 1) |>
    dplyr::mutate(study_id = str_c("P", str_pad(dplyr::row_number(), 3, pad = "0"))) |>
    dplyr::select(study_id, Entity, in_NET, in_Sarcoma, in_Lung, GFI1_S36N_Germline,
                  MSI, HRD_score, BRCAness, TMB, SomSignature, SomSignature_Percentage,
                  HALLMARKS)

dir.create("data", showWarnings = FALSE)
WriteXLS(as.data.frame(deid), DATAFILE)

# Data

No data are distributed with this repository. Place `Table_S_deidentified.xlsx` here.
Access conditions are described in the Data Availability statement of the article.

| Column | Content |
|---|---|
| `study_id` | Random study identifier |
| `Entity` | Broad tumour type: NET, Sarcoma, Lung, Other (one per patient) |
| `in_NET`, `in_Sarcoma`, `in_Lung` | Membership in the subgroup analyses (a patient can belong to two) |
| `GFI1_S36N_Germline` | Germline carrier status (TRUE/FALSE) |
| `MSI` | MSI status |
| `HRD_score` | HRD score |
| `BRCAness` | Relative contribution of signature AC3 (%) |
| `TMB` | Tumour mutational burden |
| `SomSignature`, `SomSignature_Percentage` | Comma-separated signatures and contributions |
| `HALLMARKS` | Comma-separated Hallmark gene sets enriched in the patient |

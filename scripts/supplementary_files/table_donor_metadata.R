# Description -------------------------------------------------------------
# Disclaimer: This script was drafted with CLAUDE, based on my previous scripts.
# This script was manually inspected and run my me. 
#
# Supplementary table: donor metadata
# One row per donor per dataset (ic_id_dataset_donor), as some donors are found in more
# than one dataset. ic_id_donor_overall links the same donor across datasets.
# Includes the reported and harmonized donor information, predicted sex, number of cells,
# and flags for revoked samples, duplicated donors and donors excluded from donor-level analyses.
#
# Donor-level columns should have one value per donor and dataset. If a column has more than
# one value for a donor, the values are collapsed with "; " and the column is printed,
# so it can be checked.
#
# Inputs
#   data/supplementary_files/meta_data.csv   (per cell metadata of the final atlas)
#   data/duplicated_donors.csv               (donor / dataset copies removed as duplicates)
#   data/excluded_donors.csv                 (duplicates + revoked, removed in donor-level analyses)
#
# Outputs (data/supplementary_files/tables/)
#   supplementary_table_donor_metadata.csv
#
# in terminal: Rscript islet_cartography_scrna/scripts/supplementary_files/table_donor_metadata.R

# Set up ------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
out_path <- here::here("islet_cartography_scrna/data/supplementary_files/tables")
create_directories(out_path)

# Donor-level columns
donor_cols <- c(
  "donor", "age_years", "sex", "gender", "sex_gender", "sex_predicted", "bmi",
  "hba_1_c_percent", "disease", "disease_harmonized", "disease_hba1c",
  "ethnicity", "ethnicity_broad_harmonized", "ethnicity_sub_harmonized",
  "cause_of_death", "cause_of_death_broad_harmonized", "cause_of_death_sub_harmonized",
  "diabetes_medication_harmonized", "islet_center", "islet_allocation_facility",
  "cold_ischemia_hours", "islet_culture_hours", "islet_culture_medium",
  "islet_culture_medium_glucose_milimolar"
)

# Load --------------------------------------------------------------------
meta <- vroom::vroom(
  here::here("islet_cartography_scrna/data/supplementary_files/meta_data.csv"),
  col_select = tidyselect::all_of(c(
    "ic_id_donor_overall", "ic_id_dataset_donor", "ic_id_dataset", "ic_id_study",
    "name", "data_status", donor_cols
  )),
  show_col_types = FALSE
)

duplicated_donors <- vroom::vroom(
  here::here("islet_cartography_scrna/data/duplicated_donors.csv"),
  delim = "\t",
  show_col_types = FALSE
)

excluded_donors <- vroom::vroom(
  here::here("islet_cartography_scrna/data/excluded_donors.csv"),
  delim = "\t",
  show_col_types = FALSE
)

# Helper function ---------------------------------------------------------
# Collapse the unique values of a column into one string
collapse_unique <- function(x) {
  base::paste(base::sort(base::unique(stats::na.omit(base::as.character(x)))), collapse = "; ")
}

# One row per donor per dataset -------------------------------------------
donor_meta <- meta |>
  dplyr::group_by(ic_id_donor_overall, ic_id_dataset_donor, ic_id_dataset, ic_id_study) |>
  dplyr::summarise(
    name = collapse_unique(name),
    dplyr::across(tidyselect::all_of(donor_cols), collapse_unique),
    n_cells = dplyr::n(),
    n_cells_revoked = base::sum(data_status == "revoked")
  ) |>
  dplyr::ungroup() |> 
  # Empty strings (only NA) back to NA, and numbers back to numeric
  dplyr::mutate(dplyr::across(tidyselect::all_of(donor_cols), ~ dplyr::na_if(.x, ""))) |>
  readr::type_convert(col_types = readr::cols(.default = readr::col_guess()))

# Columns with more than one value for a donor (these will be character columns with "; ")
multi_value <- donor_meta |>
  dplyr::select(ic_id_dataset_donor, tidyselect::all_of(donor_cols)) |>
  dplyr::mutate(dplyr::across(-ic_id_dataset_donor, base::as.character)) |>
  tidyr::pivot_longer(-ic_id_dataset_donor, names_to = "column", values_to = "value") |>
  dplyr::filter(stringr::str_detect(value, "; "))

if (base::nrow(multi_value) > 0) {
  print("Donor-level columns with more than one value per donor:")
  print(multi_value, n = Inf)
}

# Flags -------------------------------------------------------------------
donor_meta <- donor_meta |>
  dplyr::mutate(
    # All cells of this donor in this dataset are revoked by the data provider
    revoked = n_cells_revoked == n_cells,
    # Donor was reported as non-diabetic but was reclassified as prediabetic from HbA1c
    reclassified_by_hba1c = disease_harmonized == "nd" & disease_hba1c == "pre"
  ) |>
  dplyr::left_join(
    duplicated_donors |> dplyr::mutate(removed_as_duplicate = TRUE),
    by = c("ic_id_donor_overall", "ic_id_dataset")
  ) |>
  dplyr::left_join(
    excluded_donors |> dplyr::mutate(excluded_donor_level_analyses = TRUE),
    by = c("ic_id_donor_overall", "ic_id_dataset")
  ) |>
  dplyr::mutate(dplyr::across(
    c(removed_as_duplicate, excluded_donor_level_analyses),
    ~ dplyr::coalesce(.x, FALSE)
  )) |>
  dplyr::relocate(name, donor, .after = ic_id_study) |>
  dplyr::arrange(readr::parse_number(ic_id_dataset), ic_id_donor_overall)

# Checks ------------------------------------------------------------------
stopifnot(
  "Number of donors per dataset do not match source" = base::nrow(donor_meta) == dplyr::n_distinct(meta$ic_id_dataset_donor),
  "Number of cells do not match source" = base::sum(donor_meta$n_cells) == base::nrow(meta),
  # every duplicated / excluded donor must be found in the table
  "Number of duplicated donors do not match source" = base::sum(donor_meta$removed_as_duplicate) == base::nrow(duplicated_donors),
  "Number of excluded donors do not match source" = base::sum(donor_meta$excluded_donor_level_analyses) == base::nrow(excluded_donors)
)

print(glue::glue(
  "{dplyr::n_distinct(donor_meta$ic_id_donor_overall)} donors, ",
  "{nrow(donor_meta)} donor / dataset combinations, ",
  "{dplyr::n_distinct(donor_meta$ic_id_donor_overall[!donor_meta$excluded_donor_level_analyses])} ",
  "donors in donor-level analyses"
))

# Save --------------------------------------------------------------------
vroom::vroom_write(
  donor_meta,
  file.path(out_path, "supplementary_table_donor_metadata.csv"),
  delim = ","
)

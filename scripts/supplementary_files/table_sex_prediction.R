# Description -------------------------------------------------------------
# Disclaimer: This script was drafted with CLAUDE, based on my previous scripts.
# This script was manually inspected and run by me 
#
# Supplementary table: sex prediction - after exclusion of cells from revoked samples
# One row per donor: ln(CPM + 1) of the sex-specific genes, the male and female scores,
# the recorded sex / gender, the predicted sex, why a donor was uncertain, and whether
# the predicted and recorded sex disagree. The thresholds used are added as columns.
#
# The thresholds are copied from prepare_anndata/AD_determine_sex_and_clean_adata.ipynb
# (and supplementary_figure_1.R panel A). Change them here if they are changed there.
#
# Note: the mismatch column in the input file is calculated with
# notna() & sex_predicted in the notebook. Here mismatch is recalculated as
# recorded sex known, predicted sex m or f, and the two differ.
#
# Inputs
#   data/sex_predicted/files/sex_predicted_results.csv
#
# Outputs (data/supplementary_files/tables/)
#   supplementary_table_sex_prediction.csv
#
# in terminal: Rscript islet_cartography_scrna/scripts/supplementary_files/table_sex_prediction.R

# Set up ------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
out_path <- here::here("islet_cartography_scrna/data/supplementary_files/tables")
create_directories(out_path)

# Thresholds (ln(CPM + 1)), from AD_determine_sex_and_clean_adata.ipynb
male_high <- 1.9
male_low <- 0.6
female_high <- 1.7
female_low <- 1.4

# Load --------------------------------------------------------------------
sex <- vroom::vroom(
  here::here("islet_cartography_scrna/data/sex_predicted/files/sex_predicted_results.csv"),
  show_col_types = FALSE
)

# Preprocess --------------------------------------------------------------
table_out <- sex |>
  dplyr::select(
    ic_id_donor_overall, n_cells, lib_size,
    tidyselect::ends_with("_logcpm"),
    male_score, female_score,
    recorded_sex_gender = sex_gender,
    sex_predicted, uncertain_reason
  ) |>
  dplyr::rename_with(~ stringr::str_replace(.x, "_logcpm$", "_ln_cpm"), tidyselect::ends_with("_logcpm")) |>
  dplyr::mutate(
    mismatch = !base::is.na(recorded_sex_gender) &
      sex_predicted %in% c("m", "f") &
      recorded_sex_gender != sex_predicted,
    threshold_male_high = male_high,
    threshold_male_low = male_low,
    threshold_female_high = female_high,
    threshold_female_low = female_low
  ) |>
  dplyr::arrange(dplyr::desc(mismatch), ic_id_donor_overall)

# Checks ------------------------------------------------------------------
# Predicted sex must agree with the thresholds
check <- table_out |>
  dplyr::mutate(expected = dplyr::case_when(
    male_score >= male_high & female_score <= female_low ~ "m",
    female_score >= female_high & male_score <= male_low ~ "f",
    .default = "uncertain"
  ))

n_disagree <- base::sum(check$expected != check$sex_predicted, na.rm = TRUE)
if (n_disagree > 0) {
  warning(glue::glue("{n_disagree} donors have a predicted sex that does not match the thresholds - check the thresholds"))
}

print(table_out |> dplyr::count(sex_predicted, recorded_sex_gender, mismatch))

# Save --------------------------------------------------------------------
vroom::vroom_write(
  table_out,
  file.path(out_path, "supplementary_table_sex_prediction.csv"),
  delim = ",",
  na = ""
)

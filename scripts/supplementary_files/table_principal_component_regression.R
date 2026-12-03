# Description -------------------------------------------------------------
# Disclaimer: This script was drafted with CLAUDE, based on my previous scripts.
# This script was manually inspected and run by me.
#
# Supplementary table: principal component regression (PCR)
# One row per candidate covariate: the observed PCR score, the empirical p-value from the
# permutation test, the summary of the permuted scores, and whether the covariate was used
# as a batch covariate for integration.
# Covariates that were not tested because of missing values are added at the bottom.
#
# The covariates are copied from integrate/AA_preapre_for_integration.ipynb (cells 6 and 11).
# Change them here if they are changed there.
#
# Inputs
#   data/integrate/files/pcr_permutation_results.csv   (observed R2 and empirical p-value)
#   data/integrate/files/pcr_permutation_r2.csv        (R2 of each permutation)
#
# Outputs (data/supplementary_files/tables/)
#   supplementary_table_principal_component_regression.csv
#
# in terminal: Rscript islet_cartography_scrna/scripts/supplementary_files/table_principal_component_regression.R

# Set up ------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
out_path <- here::here("islet_cartography_scrna/data/supplementary_files/tables")
create_directories(out_path)

# Covariates used as batch covariates in integration
batch_covariates <- c("ic_id_donor_overall", "ic_id_study_overall", "library_prep", "cell_nuclei")

# Readable names
covariate_labels <- c(
  ic_id_donor_overall = "Donor",
  ic_id_study_overall = "Study",
  library_prep = "Library preparation",
  strandedness = "Strandedness",
  cell_nuclei = "Cell or nucleus input",
  count_quantification = "Count quantification (read- or UMI-based)",
  count_molecule = "Transcript coverage (full-length or 3')"
)

# Load --------------------------------------------------------------------
pcr <- vroom::vroom(
  here::here("islet_cartography_scrna/data/integrate/files/pcr_permutation_results.csv"),
  show_col_types = FALSE
)

pcr_perm <- vroom::vroom(
  here::here("islet_cartography_scrna/data/integrate/files/pcr_permutation_r2.csv"),
  show_col_types = FALSE
) |>
  dplyr::select(-1) # row index from pandas

# Permuted scores ---------------------------------------------------------
perm_summary <- pcr_perm |>
  tidyr::pivot_longer(tidyselect::everything(), names_to = "covariate", values_to = "permuted_r2") |>
  dplyr::group_by(covariate) |>
  dplyr::summarise(
    n_permutations = dplyr::n(),
    permuted_r2_mean = base::mean(permuted_r2),
    permuted_r2_max = base::max(permuted_r2),
    .groups = "drop"
  )

# Combine -----------------------------------------------------------------
table_out <- pcr |>
  dplyr::left_join(perm_summary, by = "covariate") |>
  dplyr::mutate(
    covariate_label = covariate_labels[covariate],
    tested = TRUE,
    used_as_batch_covariate = covariate %in% batch_covariates,
    .after = covariate
  ) |>
  dplyr::rename(pcr_score = observed_r2, p_value = empirical_p) |>
  dplyr::arrange(dplyr::desc(pcr_score))

# Checks ------------------------------------------------------------------
# p-value should be (n + 1) / (N + 1)
check_p <- pcr |>
  dplyr::left_join(
    pcr_perm |>
      tidyr::pivot_longer(tidyselect::everything(), names_to = "covariate", values_to = "permuted_r2"),
    by = "covariate"
  ) |>
  dplyr::group_by(covariate) |>
  dplyr::summarise(
    p_recalculated = (base::sum(permuted_r2 >= observed_r2) + 1) / (dplyr::n() + 1),
    p_saved = base::unique(empirical_p),
    .groups = "drop"
  )

stopifnot(base::all(base::abs(check_p$p_recalculated - check_p$p_saved) < 1e-12))

# Save --------------------------------------------------------------------
vroom::vroom_write(
  table_out,
  file.path(out_path, "supplementary_table_principal_component_regression.csv"),
  delim = ",",
  na = ""
)

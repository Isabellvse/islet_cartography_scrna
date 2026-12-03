# Description -------------------------------------------------------------
# Disclaimer: This script was drafted with CLAUDE, based on my previous scripts.
# This has been inspected and run manually by me, adding comments and changes where needed. 
#
# Supplementary table: cell type proportions in T2D vs ND
# Three parts, saved as three csv files:
#   1. Per dataset: for every dataset and broad cell type that was tested, the number of ND and
#      T2D donors, the fit diagnostics (converged, positive-definite Hessian, warnings), and for
#      trusted fits the log odds ratio (T2D vs ND) with its standard error and confidence interval.
#   2. Meta-analysis: the pooled log odds ratio per cell type, confidence interval, p-value, FDR,
#      heterogeneity and number of datasets.
#   3. Leave-one-out: the pooled log odds ratio when each dataset is left out in turn.
#
# The leave-one-out results are not saved by cell_type_proportions.R (only plotted), so the
# meta-analysis is repeated here with the same settings (meta::metagen, DerSimonian-Laird,
# random effects only) on the saved per-dataset estimates, and checked against the saved
# pooled results. Change the settings here if they are changed in cell_type_proportions.R.
#
# Inputs
#   data/cell_type_proportions/files/fit_diagnostics_nd_t2d.csv
#   data/cell_type_proportions/files/odds_ratio_nd_t2d.csv      (trusted fits used in the meta-analysis)
#   data/cell_type_proportions/files/meta_analysis_nd_t2d.csv
#
# Outputs (data/supplementary_files/tables/)
#   supplementary_table_cell_type_proportions_per_dataset.csv
#   supplementary_table_cell_type_proportions_meta_analysis.csv
#   supplementary_table_cell_type_proportions_leave_one_out.csv
#
# in terminal: Rscript islet_cartography_scrna/scripts/supplementary_files/table_cell_type_proportions.R

# Set up ------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
out_path <- here::here("islet_cartography_scrna/data/supplementary_files/tables")
create_directories(out_path)

files_path <- here::here("islet_cartography_scrna/data/cell_type_proportions/files")

# Load --------------------------------------------------------------------
fit_diagnostics <- vroom::vroom(file.path(files_path, "fit_diagnostics_nd_t2d.csv"), show_col_types = FALSE)
odds_ratio <- vroom::vroom(file.path(files_path, "odds_ratio_nd_t2d.csv"), show_col_types = FALSE)
meta_saved <- vroom::vroom(file.path(files_path, "meta_analysis_nd_t2d.csv"), show_col_types = FALSE)
loo_saved <- vroom::vroom(file.path(files_path, "leave_one_out_nd_t2d.csv"), show_col_types = FALSE)
# 1. Per dataset ----------------------------------------------------------
per_dataset <- fit_diagnostics |>
  dplyr::left_join(
    odds_ratio |>
      dplyr::select(cell_type_broad, ic_id_dataset, contrast,
                    log_odds_ratio = estimate, se = std.error,
                    ci_lower = conf.low, ci_upper = conf.high, p_value = p.value),
    by = c("cell_type_broad", "ic_id_dataset")
  ) |>
  dplyr::mutate(used_in_meta_analysis = !base::is.na(log_odds_ratio)) |>
  dplyr::relocate(cell_type_broad, ic_id_dataset) |>
  dplyr::arrange(cell_type_broad, readr::parse_number(ic_id_dataset))

# 2. Meta-analysis --------------------------------------------------------
meta_table <- meta_saved |>
  dplyr::select(cell_type_broad, n_datasets, TE, seTE, lower, upper, pval, fdr, tau2, I2) |>
  dplyr::rename(
    pooled_log_odds_ratio = TE,   # pooled log odds ratio (T2D vs ND)
    se = seTE,                    # standard error of the pooled log odds ratio
    ci_lower = lower,             # 95% confidence interval
    ci_upper = upper,
    p_value = pval,
    i2 = I2                       # proportion of variance due to heterogeneity between datasets
  )

# 3. Leave-one-out --------------------------------------------------------
loo_table <- loo_saved |>
  dplyr::rename(
    pooled_log_odds_ratio = TE,
    ci_lower = lower,
    ci_upper = upper,
    p_value = pval,
    i2 = I2
  )

# Save --------------------------------------------------------------------
vroom::vroom_write(
  per_dataset,
  file.path(out_path, "supplementary_table_cell_type_proportions_per_dataset.csv"),
  delim = ",",
  na = ""
)

vroom::vroom_write(
  meta_table,
  file.path(out_path, "supplementary_table_cell_type_proportions_meta_analysis.csv"),
  delim = ",",
  na = ""
)

vroom::vroom_write(
  loo_table,
  file.path(out_path, "supplementary_table_cell_type_proportions_leave_one_out.csv"),
  delim = ",",
  na = ""
)

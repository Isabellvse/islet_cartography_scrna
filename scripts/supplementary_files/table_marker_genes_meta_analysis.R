# Description -------------------------------------------------------------
# Disclaimer: This script was drafted with CLAUDE, based on my previous scripts.
# This script was manually inspected and run by me 
#
# Supplementary table: marker genes from the meta-analysis
# Two parts, saved as two csv files:
#   1. All genes: for each cell type and gene tested in at least four datasets, the pooled
#      log2 fold change, confidence interval, p-value and FDR, heterogeneity, direction agreement,
#      leave-one-out result, expression, every robust-marker criterion and whether the gene is
#      a robust marker. Both comparisons are included:
#        broad:   each broad cell type vs all other cells
#        between: closely related cell types vs their partner (e.g. ductal vs ductal mucin)
#   2. Robust markers: only the robust markers, ranked within each cell type.
#
# Genes tested in only two or three datasets are in the meta-analysis output
# (data/marker_genes/<comparison>/meta_pooled/) but were not considered as robust markers,
# and are therefore not in this table.
#
# Inputs
#   data/marker_genes/cell_type_broad/robust_markers/all_genes_criteria.csv
#   data/marker_genes/cell_type_between/robust_markers/all_genes_criteria.csv
#
# Outputs (data/supplementary_files/tables/)
#   supplementary_table_marker_genes_meta_analysis_all_genes.csv
#   supplementary_table_marker_genes_meta_analysis_robust_markers.csv
#
# in terminal: Rscript islet_cartography_scrna/scripts/supplementary_files/table_marker_genes_meta_analysis.R

# Set up ------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
out_path <- here::here("islet_cartography_scrna/data/supplementary_files/tables")
create_directories(out_path)

marker_path <- here::here("islet_cartography_scrna/data/marker_genes")

# Load --------------------------------------------------------------------
broad <- vroom::vroom(
  file.path(marker_path, "cell_type_broad/robust_markers/all_genes_criteria.csv"),
  show_col_types = FALSE
)

between <- vroom::vroom(
  file.path(marker_path, "cell_type_between/robust_markers/all_genes_criteria.csv"),
  show_col_types = FALSE
)

# Preprocess --------------------------------------------------------------
# Same columns for both comparisons
broad <- broad |>
  dplyr::rename(cell_type = cell_type_broad) |>
  dplyr::mutate(comparison = "broad", reference = "all other cells", pair = NA_character_)

between <- between |>
  dplyr::mutate(comparison = "between", pair = base::as.character(pair))

table_all <- dplyr::bind_rows(broad, between) |>
  dplyr::select(
    comparison, cell_type, reference, pair, gene_symbol,
    # meta-analysis
    pooled_log2fc = TE, se = seTE, ci_lower = lower, ci_upper = upper,
    p_value = pval, fdr, tau2, i2 = I2,
    n_datasets, n_datasets_cell_type, n_agree_direction = n_agree_dir, prop_agree_direction = prop_agree,
    # leave-one-out
    loo_min_log2fc = loo_min_TE, loo_min_ci_lower = loo_min_lower, loo_all_significant = loo_all_sig,
    # expression
    mean_expr, pct_expr, mean_expr_other, pct_expr_other, highest_mean,
    # criteria
    pass_effect, pass_direction, pass_loo, pass_expression,
    n_cell_types_up, pass_specific, robust, rank,
    meta_warning = warn_msg
  ) |>
  dplyr::arrange(comparison, cell_type, dplyr::desc(robust), rank, fdr)

# Robust markers only
table_robust <- table_all |>
  dplyr::filter(robust) |>
  dplyr::arrange(comparison, cell_type, rank)

# Checks ------------------------------------------------------------------
# A gene can only be listed once per cell type and comparison
stopifnot(
  table_all |> dplyr::count(comparison, cell_type, gene_symbol) |> dplyr::pull(n) |> base::max() == 1
)

if (base::any(table_all$n_datasets < 4)) {
  warning("Some genes were tested in fewer than four datasets - check the description of the table")
}

print(
  table_robust |>
    dplyr::count(comparison, cell_type, name = "n_robust_markers"),
  n = Inf
)

# Save --------------------------------------------------------------------
vroom::vroom_write(
  table_all,
  file.path(out_path, "supplementary_table_marker_genes_meta_analysis_all_genes.csv"),
  delim = ",",
  na = ""
)

vroom::vroom_write(
  table_robust,
  file.path(out_path, "supplementary_table_marker_genes_meta_analysis_robust_markers.csv"),
  delim = ",",
  na = ""
)

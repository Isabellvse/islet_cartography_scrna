# Description -------------------------------------------------------------
# Disclaimer: This script was drafted with CLAUDE, based on my previous scripts.
# This script has been manually run and inspected by me 
#
# Supplementary table: differential expression between T2D and ND
# Three parts, saved as three csv files:
#   1. Per dataset: the PyDESeq2 results (T2D vs ND) per cell type and dataset.
#   2. Meta-analysis: the pooled results per cell type and gene (meta::metagen, random effects),
#      with FDR (Benjamini-Hochberg within each cell type, as in nd_t2d_per_dataset_beta.R).
#   3. Leave-one-out: the pooled results when each dataset is left out in turn.
#
# Inputs
#   data/differential_genes_across_disease/nd_t2d_per_dataset/<cell type>.csv
#   data/differential_genes_across_disease/nd_t2d_per_dataset/meta_pooled/<cell type>.csv
#   data/differential_genes_across_disease/nd_t2d_per_dataset/meta_forest_loo/<cell type>.csv
#
# Outputs (data/supplementary_files/tables/)
#   supplementary_table_differential_expression_nd_t2d_per_dataset.csv
#   supplementary_table_differential_expression_nd_t2d_meta_analysis.csv
#   supplementary_table_differential_expression_nd_t2d_leave_one_out.csv
#
# in terminal: Rscript islet_cartography_scrna/scripts/supplementary_files/table_differential_expression_nd_t2d.R

# Set up ------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
out_path <- here::here("islet_cartography_scrna/data/supplementary_files/tables")
create_directories(out_path)

de_path <- here::here("islet_cartography_scrna/data/differential_genes_across_disease/nd_t2d_per_dataset")

# Helper functions --------------------------------------------------------
# Read one csv per cell type and combine, with the cell type (file name) as a column
read_per_cell_type <- function(paths, ...) {
  purrr::imap(paths, \(path, cell_type) {
    vroom::vroom(path, show_col_types = FALSE, ...) |>
      dplyr::mutate(cell_type = cell_type, .before = 1)
  }) |>
    purrr::list_rbind()
}

# Paths -------------------------------------------------------------------
per_dataset_paths <- base::list.files(de_path, pattern = "\\.csv$", full.names = TRUE) |>
  purrr::discard(\(x) stringr::str_detect(
    base::basename(x),
    "_sample_meta\\.csv$|^mean_genes_expressed|^percentage_of_genes_expressed"
  )) |>
  purrr::set_names(\(x) stringr::str_remove(base::basename(x), "\\.csv$"))

meta_paths <- base::list.files(file.path(de_path, "meta_pooled"), pattern = "\\.csv$", full.names = TRUE) |>
  purrr::set_names(\(x) stringr::str_remove(base::basename(x), "\\.csv$"))

loo_paths <- base::list.files(file.path(de_path, "meta_forest_loo"), pattern = "\\.csv$", full.names = TRUE) |>
  purrr::set_names(\(x) stringr::str_remove(base::basename(x), "\\.csv$"))

# Load --------------------------------------------------------------------
## 1. Per dataset ----
per_dataset <- read_per_cell_type(
  per_dataset_paths,
  col_select = c(gene_symbol, dataset, n_donors, nd, t2d, min_cells,
                 baseMean, log2FoldChange, lfcSE, stat, pvalue, padj)
) |> 
  dplyr::rename(
    log2fc = log2FoldChange,
    p_value = pvalue,
    fdr = padj
  )

## 2. Meta-analysis ----
meta_pooled <- read_per_cell_type(
  meta_paths,
  col_select = c(gene_symbol, n_datasets, TE, seTE, lower, upper, statistic, pval,
                 tau2, I2, pval.Q, n_agree_dir, prop_agree)
) |>
  dplyr::group_by(cell_type) |>
  dplyr::mutate(fdr = stats::p.adjust(pval, method = "fdr"), .after = pval) |>
  dplyr::ungroup() |>
  dplyr::rename(
    pooled_log2fc = TE,               # pooled log2 fold change (T2D vs ND)
    se = seTE,                        # standard error of the pooled log2 fold change
    ci_lower = lower,                 # 95% confidence interval
    ci_upper = upper,
    z = statistic,                    # test statistic
    p_value = pval,
    i2 = I2,                          # proportion of variance due to heterogeneity between datasets
    p_value_heterogeneity = pval.Q,   # Cochran's Q test
    n_agree_direction = n_agree_dir,  # number of datasets with the same direction as the pooled estimate
    prop_agree_direction = prop_agree
  )

## 3. Leave-one-out ----
loo <- read_per_cell_type(loo_paths)
loo <- loo |> 
  dplyr::rename(
    pooled_log2fc = TE,               # pooled log2 fold change (T2D vs ND)
    ci_lower = lower,                 # 95% confidence interval
    ci_upper = upper,
    p_value = pval,
    i2 = I2,
  )

# Save --------------------------------------------------------------------
vroom::vroom_write(
  per_dataset,
  file.path(out_path, "supplementary_table_differential_expression_nd_t2d_per_dataset.csv"),
  delim = ",",
  na = ""
)

vroom::vroom_write(
  meta_pooled,
  file.path(out_path, "supplementary_table_differential_expression_nd_t2d_meta_analysis.csv"),
  delim = ",",
  na = ""
)

vroom::vroom_write(
  loo,
  file.path(out_path, "supplementary_table_differential_expression_nd_t2d_leave_one_out.csv"),
  delim = ",",
  na = ""
)

# Description -------------------------------------------------------------
# Disclaimer: This script was drafted with CLAUDE, based on cell_type_broad_robust_markers.R
# After wards the script was manually inspected and run by me.
# Adjusting code and comments where it is nessesary

# Select robust marker genes between pairs of cell (sub)types from the
# meta-analysis output of cell_type_between.R (meta_pooled and meta_forest_loo).
# Each cell type is only compared against its partner in the pair
# (see comparison_pairs, as defined in
# annotate/AF_marker_genes_deseq2_cell_type_between_unique_donor.ipynb).
#
# A gene is called a robust marker of a cell type (vs its partner) if it:
#   1. was tested in at least `min_datasets` datasets
#   2. has a large and significant pooled log2 fold change
#      (BH-adjusted within cell type)
#   3. goes in the same direction in most datasets
#   4. stays significant in every leave-one-out analysis (based on lower confidence interval)
#   5. has a higher mean expression in the target cell type than in its partner
#   6. is significantly up (step 2) in only this cell type of the pair
#
# Robust markers are then ranked within each cell type by preference:
#   a. expressed in at least `min_pct` % of the target cells
#   b. among genes passing a: tested in at least `prefer_n_datasets` datasets
#   c. the lower bound of the 95% CI of the pooled log2 fold change
# Genes failing a or b are kept, but ranked below those that pass, so every
# cell type gets a marker list.

# in terminal: Rscript islet_cartography_scrna/scripts/marker_genes/cell_type_between_robust_markers.R

# Setup -------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
set.seed(1000)

base_path <- here::here("islet_cartography_scrna/data/marker_genes/cell_type_between")
deseq_path <- here::here("islet_cartography_scrna/data/annotate/deseq_onevsother_unique_between")
dir.create(paste0(base_path, "/", "robust_markers"), showWarnings = FALSE)

# Thresholds --------------------------------------------------------------
# Filters
min_datasets <- 4     # minimum number of datasets the gene was tested in
fdr_cutoff   <- 0.05  # maximum BH-adjusted p-value
min_lfc      <- 1     # minimum pooled log2 fold change
min_agree    <- 0.8   # minimum fraction of datasets with same direction as pooled estimate

# Ranking preferences
min_pct           <- 50  # preferred minimum % of target cells expressing the gene
prefer_n_datasets <- 4   # preferred minimum number of datasets the gene was tested in

n_top <- 50  # number of top robust markers to save per cell type

# Comparison pairs --------------------------------------------------------
# Target cell type, the reference it was compared against, and the pair it belongs to
comparison_pairs <- tibble::tribble(
  ~cell_type,           ~reference,           ~pair,
  "endothelial",        "pericyte",           "endothelial_vs_pericyte",
  "pericyte",           "endothelial",        "endothelial_vs_pericyte",
  "acinar",             "acinar_reg_plus",    "acinar_vs_acinar_reg_plus",
  "acinar_reg_plus",    "acinar",             "acinar_vs_acinar_reg_plus",
  "ductal",             "ductal_mucin",       "ductal_vs_ductal_mucin",
  "ductal_mucin",       "ductal",             "ductal_vs_ductal_mucin",
  "stellate_quiescent", "stellate_activated", "stellate_quiescent_vs_stellate_activated",
  "stellate_activated", "stellate_quiescent", "stellate_quiescent_vs_stellate_activated"
)

# Check pairs against the reference used in the DESeq2 run
deseq_pairs <- list.files(deseq_path, pattern = "_sample_meta\\.csv$", full.names = TRUE) |>
  purrr::map(\(x) vroom::vroom(x, show_col_types = FALSE, col_select = c(target, reference))) |>
  purrr::list_rbind() |>
  dplyr::distinct(cell_type = target, reference)

stopifnot(nrow(dplyr::anti_join(deseq_pairs, comparison_pairs, by = c("cell_type", "reference"))) == 0)

# Load --------------------------------------------------------------------
# Pooled meta-analysis results
pooled_paths <- list.files(paste0(base_path, "/meta_pooled"), pattern = "\\.csv$", full.names = TRUE) |>
  purrr::set_names(\(x) stringr::str_remove(basename(x), "\\.csv$"))

# Leave-one-out results
loo_paths <- list.files(paste0(base_path, "/meta_forest_loo"), pattern = "\\.csv$", full.names = TRUE) |>
  purrr::set_names(\(x) stringr::str_remove(basename(x), "\\.csv$"))

stopifnot(identical(names(pooled_paths), names(loo_paths)))
stopifnot(all(names(pooled_paths) %in% comparison_pairs$cell_type))

# Percentage of cells expressing each gene per cell type (0-100)
pct_expr <- vroom::vroom(
  here::here("islet_cartography_scrna/data/annotate/deseq_onevsother_unique_between/percentage_of_genes_expressed.csv"),
  show_col_types = FALSE) |>
  tidyr::pivot_longer(-gene_symbol,
                      names_to = "cell_type",
                      names_prefix = "pct_expr_cluster_",
                      values_to = "pct_expr")

# Mean expression of each gene per cell type
mean_expr <- vroom::vroom(
  here::here("islet_cartography_scrna/data/annotate/deseq_onevsother_unique_between/mean_genes_expressed.csv"),
  show_col_types = FALSE) |>
  tidyr::pivot_longer(-gene_symbol,
                      names_to = "cell_type",
                      values_to = "mean_expr")

stopifnot(all(c(comparison_pairs$cell_type, comparison_pairs$reference) %in% unique(mean_expr$cell_type)))

# Expression specificity --------------------------------------------------
# Percentage expressed can be high in both cell types (ambient RNA),
# so specificity is based on mean expression: is the target cell type
# higher expressing than its partner (reference) in the pair?
expr <- mean_expr |>
  dplyr::left_join(pct_expr, by = c("gene_symbol", "cell_type"))

expr_spec <- comparison_pairs |>
  dplyr::left_join(expr, by = "cell_type") |>
  dplyr::left_join(expr |> dplyr::rename(mean_expr_other = mean_expr,
                                         pct_expr_other  = pct_expr),
                   by = c("reference" = "cell_type", "gene_symbol")) |>
  dplyr::mutate(highest_mean = mean_expr >= mean_expr_other & mean_expr > 0) |>
  dplyr::select(gene_symbol, cell_type, reference, pair, mean_expr, pct_expr,
                highest_mean, mean_expr_other, pct_expr_other)

# Functions ---------------------------------------------------------------
#' Load pooled results and summarise leave-one-out for one cell type
#'
#' @param pooled_path path to meta_pooled csv
#' @param loo_path path to meta_forest_loo csv
#' @param cell_type cell type name, e.g. "ductal"
#'
#' @returns a dataframe with one row per gene
summarise_cell_type <- function(pooled_path, loo_path, cell_type) {
  message("Processing: ", cell_type)

  # Pooled random-effects results (DerSimonian-Laird, classic CI)
  pooled <- vroom::vroom(pooled_path, show_col_types = FALSE,
                         col_select = c(gene_symbol, TE, seTE, lower, upper, pval,
                                        tau2, I2, n_datasets, n_agree_dir, prop_agree,
                                        warned, warn_msg))

  # Number of datasets available for this cell type, i.e. the highest number
  # of datasets any gene was tested in (reported only)
  n_datasets_cell_type <- max(pooled$n_datasets, na.rm = TRUE)

  # Leave-one-out: does the gene stay significantly up when any one dataset is left out?
  loo <- vroom::vroom(loo_path, show_col_types = FALSE,
                      col_select = c(gene_symbol, TE, lower, type)) |>
    dplyr::filter(type == "dataset") |>
    dplyr::summarise(
      loo_min_TE    = min(TE),
      loo_min_lower = min(lower),
      # This is because we only want genes that are upregulated
      # And it should be significant in all datasets
      loo_all_sig   = all(lower > 0),
      .by = gene_symbol)

  pooled |>
    dplyr::filter(n_datasets >= min_datasets) |>
    dplyr::mutate(
      fdr = stats::p.adjust(pval, method = "BH"),
      cell_type = cell_type,
      n_datasets_cell_type = n_datasets_cell_type
    ) |>
    dplyr::left_join(loo, by = "gene_symbol")
}

# Run ---------------------------------------------------------------------
meta_res <- pooled_paths |>
  purrr::imap(\(x, idx) summarise_cell_type(
    pooled_path = x,
    loo_path    = loo_paths[[idx]],
    cell_type   = idx)) |>
  purrr::list_rbind()

# Select robust markers ---------------------------------------------------
markers <- meta_res |>
  dplyr::left_join(expr_spec, by = c("gene_symbol", "cell_type")) |>
  dplyr::mutate(
    pass_effect     = fdr < fdr_cutoff & TE >= min_lfc,
    pass_direction  = prop_agree >= min_agree,
    pass_loo        = loo_all_sig %in% TRUE,
    pass_expression = highest_mean %in% TRUE
  ) |>
  # In how many cell types of the pair is the gene significantly up?
  dplyr::group_by(pair, gene_symbol) |>
  dplyr::mutate(n_cell_types_up = sum(pass_effect, na.rm = TRUE)) |>
  dplyr::ungroup() |>
  dplyr::mutate(
    pass_specific = n_cell_types_up == 1,
    robust = pass_effect & pass_direction & pass_loo & pass_expression & pass_specific,
    robust = robust %in% TRUE
  ) |>
  # Ranking preferences: prefer_datasets only counts for genes that also pass min_pct
  dplyr::mutate(
    prefer_pct      = (pct_expr >= min_pct) %in% TRUE,
    prefer_datasets = prefer_pct & n_datasets >= prefer_n_datasets
  ) |>
  # Rank robust markers: first by % expressing, then (within those) by number
  # of datasets, then by the lower bound of the 95% CI
  dplyr::group_by(cell_type) |>
  dplyr::arrange(dplyr::desc(robust),
                 dplyr::desc(prefer_pct),
                 dplyr::desc(prefer_datasets),
                 dplyr::desc(lower),
                 .by_group = TRUE) |>
  dplyr::mutate(rank = dplyr::if_else(robust, dplyr::row_number(), NA_integer_)) |>
  dplyr::ungroup()

# Overview ----------------------------------------------------------------
# Number of genes passing each step, per cell type
overview <- markers |>
  dplyr::summarise(
    n_datasets_cell_type  = dplyr::first(n_datasets_cell_type),
    n_tested              = dplyr::n(),
    n_effect              = sum(pass_effect, na.rm = TRUE),
    n_effect_dir          = sum(pass_effect & pass_direction, na.rm = TRUE),
    n_effect_dir_loo      = sum(pass_effect & pass_direction & pass_loo, na.rm = TRUE),
    n_robust              = sum(robust),
    n_robust_pct          = sum(robust & prefer_pct),
    n_robust_pct_datasets = sum(robust & prefer_datasets),
    .by = c(pair, cell_type, reference))
print(overview, n = Inf, width = Inf)

# Top 4 markers per cell type
top_4 <- markers |>
  dplyr::filter(robust, rank <= 4) |>
  dplyr::select(pair, cell_type, reference, rank, gene_symbol, TE, lower, n_datasets,
                n_datasets_cell_type, pct_expr, pct_expr_other, prefer_pct, prefer_datasets)

print(top_4, n = Inf, width = Inf)
# Save --------------------------------------------------------------------
# All genes with all criteria
markers |>
  vroom::vroom_write(paste0(base_path, "/robust_markers/all_genes_criteria.csv"), delim = ",")

# Robust markers only
markers |>
  dplyr::filter(robust) |>
  vroom::vroom_write(paste0(base_path, "/robust_markers/robust_markers.csv"), delim = ",")

# Top robust markers per cell type
markers |>
  dplyr::filter(robust, rank <= n_top) |>
  vroom::vroom_write(paste0(base_path, "/robust_markers/robust_markers_top", n_top, ".csv"), delim = ",")

# Overview
overview |>
  vroom::vroom_write(paste0(base_path, "/robust_markers/overview.csv"), delim = ",")

# Top 4 marker genes
top_4 |>
  vroom::vroom_write(paste0(base_path, "/robust_markers/top_4.csv"), delim = ",")

# Description -------------------------------------------------------------
# Disclaimer: This script was drafted with CLAUDE, based on cell_type_broad_forest.R
# After wards the script was manually inspected and run by me.
# Adjusting code and comments where it is necessary

# Forest plots (meta-analysis and leave-one-out) for the top 4 robust marker
# genes per cell type vs its partner in the pair
# (output of cell_type_between_robust_markers.R).
# Data come from the meta_forest and meta_forest_loo output of cell_type_between.R,
# which are already in the format returned by forest_plot_meta() and forest_plot_loo().
# Plots are made with meta_forest_plot() and loo_forest_plot(),
# in the same manner as in cell_type_proportions.R

# in terminal: Rscript islet_cartography_scrna/scripts/marker_genes/cell_type_between_forest.R

# Setup -------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
set.seed(1000)

base_path <- here::here("islet_cartography_scrna/data/marker_genes/cell_type_between")

# Load --------------------------------------------------------------------
# Top 4 robust markers per cell type
top_4 <- vroom::vroom(paste0(base_path, "/robust_markers/top_4.csv"), show_col_types = FALSE) |>
  dplyr::select(pair, cell_type, reference, rank, gene_symbol)

#' Load forest data for the top 4 marker genes of one cell type
#'
#' @param path path to meta_forest or meta_forest_loo csv
#' @param genes character vector of genes to keep
#' @param label_col column with the y-axis labels ("dataset" for meta, "omitted" for loo)
#'
#' @returns a dataframe, nested by gene_symbol
load_forest <- function(path, genes, label_col) {
  vroom::vroom(path, show_col_types = FALSE) |>
    dplyr::filter(gene_symbol %in% genes) |>
    tidyr::nest(.by = gene_symbol) |>
    # csv does not keep factor order, so restore it as in forest_plot_meta()/forest_plot_loo():
    # rows are saved sorted by TE with pooled last
    dplyr::mutate(data = purrr::map(data, \(df) df |>
                                      dplyr::arrange(row) |>
                                      dplyr::mutate("{label_col}" := forcats::fct_rev(forcats::fct_inorder(.data[[label_col]])))))
}

forest_data <- top_4 |>
  tidyr::nest(genes = c(rank, gene_symbol)) |>
  dplyr::mutate(
    meta = purrr::map2(cell_type, genes, \(ct, g)
                       load_forest(path = paste0(base_path, "/meta_forest/", ct, ".csv"),
                                   genes = g$gene_symbol,
                                   label_col = "dataset")),
    loo = purrr::map2(cell_type, genes, \(ct, g)
                      load_forest(path = paste0(base_path, "/meta_forest_loo/", ct, ".csv"),
                                  genes = g$gene_symbol,
                                  label_col = "omitted"))
  )

# One row per cell type x gene, ordered by pair, cell type and rank
meta_df <- forest_data |>
  dplyr::select(pair, cell_type, reference, meta) |>
  tidyr::unnest(meta) |>
  dplyr::left_join(top_4, by = c("pair", "cell_type", "reference", "gene_symbol")) |>
  dplyr::arrange(pair, cell_type, rank)

loo_df <- forest_data |>
  dplyr::select(pair, cell_type, reference, loo) |>
  tidyr::unnest(loo) |>
  dplyr::left_join(top_4, by = c("pair", "cell_type", "reference", "gene_symbol")) |>
  dplyr::arrange(pair, cell_type, rank)

stopifnot(nrow(meta_df) == nrow(top_4), nrow(loo_df) == nrow(top_4))

# Forest plots ------------------------------------------------------------
pdf(paste0(base_path, "/meta_plots/forestplot_meta_top_4_markers.pdf"),
    width = 5,
    height = 2)
meta_df |>
  purrr::pmap(\(pair, cell_type, reference, gene_symbol, data, rank)
              meta_forest_plot(meta_df = data,
                               title = glue::glue("{gene_symbol} in {cell_type} vs {reference} cells (rank {rank})"),
                               x_axis = "Log2 fold change"))
dev.off()

# Forest plot loo ---------------------------------------------------------
pdf(paste0(base_path, "/meta_plots/forestplot_loo_top_4_markers.pdf"),
    width = 5,
    height = 2)
loo_df |>
  purrr::pmap(\(pair, cell_type, reference, gene_symbol, data, rank)
              loo_forest_plot(loo_df = data,
                              title = glue::glue("{gene_symbol} in {cell_type} vs {reference} cells (rank {rank})"),
                              x_axis = "Log2 fold change"))
dev.off()

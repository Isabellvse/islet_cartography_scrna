# Description -------------------------------------------------------------
# Disclaimer: This script was drafted with CLAUDE, based on cell_type_broad_dotplot.R
# After wards the script should be manually inspected and run by me.
# Adjusting code and comments where it is nessesary

# Dot plot of the top 4 robust marker genes per cell type vs its partner
# (output of cell_type_between_robust_markers.R).
# Only the two cell types of a pair are shown together, one panel per pair:
#   x axis: marker genes, grouped by the cell type they are a marker of
#   y axis: the two cell types of the pair
#   size:   % of cells in the cell type expressing the gene
#   colour: pooled log2 fold change (TE) from the meta-analysis
#           (cell type vs its partner in the pair)

# in terminal: Rscript islet_cartography_scrna/scripts/marker_genes/cell_type_between_dotplot.R

# Setup -------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
set.seed(1000)
vik <- khroma::color("vik")

base_path <- here::here("islet_cartography_scrna/data/marker_genes/cell_type_between")

# Colour scale is capped at +/- te_cap so a few very large fold changes
# do not wash out the rest of the plot
te_cap <- 6

# Load --------------------------------------------------------------------
# Top 4 robust markers per cell type
top_4 <- vroom::vroom(paste0(base_path, "/robust_markers/top_4.csv"), show_col_types = FALSE)

# Pair order and cell type order within each pair (target first, as in top_4)
pair_cell_types <- top_4 |>
  dplyr::distinct(pair, cell_type)

# Percentage of cells expressing each gene per cell type (0-100)
pct_expr <- vroom::vroom(
  here::here("islet_cartography_scrna/data/annotate/deseq_onevsother_unique_between/percentage_of_genes_expressed.csv"),
  show_col_types = FALSE) |>
  dplyr::filter(gene_symbol %in% top_4$gene_symbol) |>
  tidyr::pivot_longer(-gene_symbol,
                      names_to = "cell_type",
                      names_prefix = "pct_expr_cluster_",
                      values_to = "pct_expr")

# Pooled meta-analysis results (TE = pooled log2 fold change vs partner)
meta <- base::list.files(path = paste0(base_path, "/meta_pooled"),
                         pattern = "\\.csv$",
                         full.names = TRUE) |>
  purrr::set_names(~.x |> basename() |> stringr::str_remove("\\.csv$")) |>
  purrr::map(\(x) vroom::vroom(x, show_col_types = FALSE,
                               col_select = c(gene_symbol, TE))) |>
  purrr::list_rbind(names_to = "cell_type") |>
  dplyr::filter(gene_symbol %in% top_4$gene_symbol)

# Preprocess --------------------------------------------------------------
# All gene x cell type combinations within each pair
# TE is NA if the gene was not tested in that cell type (shown in grey)
dot_df <- top_4 |>
  dplyr::select(pair, marker_of = cell_type, rank, gene_symbol) |>
  dplyr::left_join(pair_cell_types, by = "pair", relationship = "many-to-many") |>
  dplyr::left_join(pct_expr, by = c("gene_symbol", "cell_type")) |>
  dplyr::left_join(meta, by = c("gene_symbol", "cell_type"))

# Plot --------------------------------------------------------------------
#' Dot plot for one pair of cell types
#'
#' @param df dot_df filtered to one pair
#'
#' @returns ggplot object
pair_dotplot <- function(df) {
  cell_type_order <- unique(df$marker_of)
  gene_order <- df |>
    dplyr::distinct(marker_of, rank, gene_symbol) |>
    dplyr::arrange(factor(marker_of, levels = cell_type_order), rank) |>
    dplyr::pull(gene_symbol)

  df |>
    dplyr::mutate(
      gene_symbol = factor(gene_symbol, levels = gene_order),
      cell_type   = factor(cell_type, levels = rev(cell_type_order)),
      marker_of   = factor(marker_of, levels = cell_type_order)
    ) |>
    ggplot2::ggplot(ggplot2::aes(x = gene_symbol, y = cell_type)) +
    ggplot2::geom_point(ggplot2::aes(size = pct_expr, colour = TE)) +
    ggplot2::facet_grid(~marker_of, scales = "free_x", space = "free_x",
                        labeller = ggplot2::as_labeller(\(x) ggplot2::label_wrap_gen(width = 10)(
                          stringr::str_to_sentence(gsub("_", " ", x))))) +
    ggplot2::scale_colour_gradientn(
      colors = vik(256),
      limits = c(-te_cap, te_cap),
      oob = scales::squish,
      na.value = "grey80",
      name = "Pooled\nlog2FC"
    ) +
    ggplot2::scale_size(range = c(0, 2), limits = c(0, 100),
                        breaks = c(25, 50, 75, 100),
                        name = "% cells\nexpressing") +
    ggplot2::scale_y_discrete(
      labels = function(y)(
        stringr::str_to_sentence(gsub("_", " ", y))
      )
    ) +
    my_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic"),
                   axis.title = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(size = 4),
                   panel.spacing.x = ggplot2::unit(0.05, "cm"))
}

plot_list <- dot_df |>
  split(~pair) |>
  purrr::map(pair_dotplot)

# Save --------------------------------------------------------------------
pdf(
  file = paste0(base_path, "/meta_plots/top_4_markers_dotplot.pdf"),
  height = 1.3,
  width = 7)
patchwork::wrap_plots(plot_list, nrow = 1) + patchwork::plot_layout(guides = "collect")
dev.off()

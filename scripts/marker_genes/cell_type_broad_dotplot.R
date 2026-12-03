# Description -------------------------------------------------------------
# Disclaimer: This script was drafted with CLAUDE
# After wards the script was manually inspected and run by me.
# Adjusting code and comments where it is nessesary

# Dot plot of the top 4 robust marker genes per broad cell type
# (output of cell_type_broad_robust_markers.R)
#   x axis: marker genes, grouped by the cell type they are a marker of
#   y axis: broad cell types
#   size:   % of cells in the cell type expressing the gene
#   colour: pooled log2 fold change (TE) from the meta-analysis
#           (cell type vs all other cell types)

# in terminal: Rscript islet_cartography_scrna/scripts/marker_genes/cell_type_broad_dotplot.R

# Setup -------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
set.seed(1000)
vik <- khroma::color("vik")

base_path <- here::here("islet_cartography_scrna/data/marker_genes/cell_type_broad")

# Colour scale is capped at +/- te_cap so a few very large fold changes
# (e.g. GHRL in epsilon) do not wash out the rest of the plot
te_cap <- 6

# Load --------------------------------------------------------------------
# Top 4 robust markers per cell type
top_4 <- vroom::vroom(paste0(base_path, "/robust_markers/top_4.csv"), show_col_types = FALSE)

# robust markers are specific to one cell type, so every gene should only appear once
stopifnot(!any(duplicated(top_4$gene_symbol)))

# Percentage of cells expressing each gene per cell type (0-100)
pct_expr <- vroom::vroom(
  here::here("islet_cartography_scrna/data/annotate/deseq_onevsother_broad_unique/percentage_of_genes_expressed.csv"),
  show_col_types = FALSE) |>
  dplyr::filter(gene_symbol %in% top_4$gene_symbol) |>
  tidyr::pivot_longer(-gene_symbol,
                      names_to = "cell_type_broad",
                      names_prefix = "pct_expr_cluster_",
                      values_to = "pct_expr")

# Pooled meta-analysis results (TE = pooled log2 fold change)
meta <- base::list.files(path = paste0(base_path, "/meta_pooled"),
                         pattern = "\\.csv$",
                         full.names = TRUE) |>
  purrr::set_names(~.x |> basename() |> stringr::str_remove("\\.csv$")) |>
  purrr::map(\(x) vroom::vroom(x, show_col_types = FALSE,
                               col_select = c(gene_symbol, TE))) |>
  purrr::list_rbind(names_to = "cell_type_broad") |>
  dplyr::filter(gene_symbol %in% top_4$gene_symbol)

# Preprocess --------------------------------------------------------------
# Order cell types and genes so marker blocks run along the diagonal
cell_type_order <- top_4 |>
  dplyr::distinct(cell_type_broad) |>
  dplyr::pull(cell_type_broad)

gene_order <- top_4 |>
  dplyr::arrange(factor(cell_type_broad, levels = cell_type_order), rank) |>
  dplyr::pull(gene_symbol)

# All gene x cell type combinations
# TE is NA if the gene was not tested in that cell type (shown in grey)
dot_df <- tidyr::expand_grid(gene_symbol = gene_order,
                             cell_type_broad = cell_type_order) |>
  dplyr::left_join(pct_expr, by = c("gene_symbol", "cell_type_broad")) |>
  dplyr::left_join(meta, by = c("gene_symbol", "cell_type_broad")) |>
  dplyr::left_join(top_4 |> dplyr::select(gene_symbol, marker_of = cell_type_broad),
                   by = "gene_symbol") |>
  dplyr::mutate(
    gene_symbol     = factor(gene_symbol, levels = gene_order),
    cell_type_broad = factor(cell_type_broad, levels = rev(cell_type_order)),
    marker_of       = factor(marker_of, levels = cell_type_order)
  )

# Plot --------------------------------------------------------------------
p_dot <- dot_df |>
  ggplot2::ggplot(ggplot2::aes(x = gene_symbol, y = cell_type_broad)) +
  ggplot2::geom_point(ggplot2::aes(size = pct_expr, colour = TE)) +
  ggplot2::facet_grid(~marker_of, scales = "free_x", space = "free_x",
                      labeller = ggplot2::as_labeller(\(x) stringr::str_to_sentence(gsub("_", " ", x)))) +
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
  ggplot2::labs(x = "Marker genes", y = "Cell type broad") +
  my_theme() +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic"),
                 strip.text = ggplot2::element_text(size = 4),
                 panel.spacing.x = ggplot2::unit(0.05, "cm"))

# Save --------------------------------------------------------------------
pdf(
  file = paste0(base_path, "/meta_plots/top_4_markers_dotplot.pdf"),
  height = 2.5,
  width = 7)
p_dot
dev.off()

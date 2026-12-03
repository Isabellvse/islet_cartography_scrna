# Description -------------------------------------------------------------
# Disclaimer: This script was drafted with CLAUDE, based on my previous scripts
# After wards the script was manually run and inspected and run by me.
# Adjusting code and comments where it is necessary

# Supplementary Figure 1: data and integration
#
# Panels
#   A  Predicted sex: XIST vs mean Y-gene log1p(CPM) per donor, coloured by recorded sex,
#      with the thresholds used for the prediction (dashed lines)
#   B  Cells per donor per study (boxplot) and number of donors per study (barplot)
#   C  Variance explained by technical covariates (PCR R²) vs permuted R²
#   D  Integration benchmark (second pass): IC latent vs scPoli, scVI, sysVI and PCA,
#      aggregate scores per variable and mean scores across variables
#   E  UMAPs coloured by cell/nuclei, study, library preparation and the
#      harmonized cell annotation from the original studies
#      (read directly from data/anndata/AH_combined.h5ad with rhdf5)
#   F  Canonical marker gene sets: UCell score per cell type (min-max scaled per gene set),
#      * = permutation test FDR <= 0.05 and score >= 0.1 above the global mean
#   G  Agreement with the original study annotation: of the cells labelled X in the atlas,
#      the fraction labelled Y by the study
#   H  Fraction of cells per dataset without a study label (unknown or excluded)
#   I  Cell type composition per donor
#
# Plot code is copied from the source scripts named above each panel; no analysis
# scripts are sourced. set_up.R is only sourced for the library path and the shared
# colour palettes. The UCell permutation test in panel F (1000 permutations over all
# cells, as in canonical_marker_genes.R) is run in this script, as its result is not
# saved by the source script. This takes several minutes.
#
# Revoked donors are handled as in each source script: removed in panels B and I
# (AA_overview.R) and already removed in the panel A results file; kept in panels
# E (as panel C in figure_1.R), F, G and H (canonical_marker_genes.R and
# AH_annotation_agreement.R do not remove them).
#
# Inputs (besides the h5ad file)
#   data/sex_predicted/files/sex_predicted_results.csv
#     (written by scripts/prepare_anndata/AD_determine_sex_and_clean_adata.ipynb)
#   data/annotate/files/obs.csv
#   data/integrate/second_pass/files/benchmark_results_per_variable.csv and benchmark_results_total.csv
#   data/integrate/files/pcr_permutation_results.csv and pcr_permutation_r2.csv
#   data/annotate/files/ucell_canonical_genes.csv
#
# Outputs (data/figures/supplementary_figure_1/)
#   supplementary_figure_1.pdf                       the figure, A4 portrait, cairo_pdf, Arial
#   supplementary_figure_1_panel_<X>_<description>.csv  the data behind each panel, to replot it
#   supplementary_figure_1_manifest.csv              panel, data file and source script for each csv
#
# in terminal: Rscript islet_cartography_scrna/scripts/figures/supplementary_figure_1.R

# Setup -------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
set.seed(1000)
iridescent <- khroma::color("iridescent")

out_path <- here::here("islet_cartography_scrna/data/figures/supplementary_figure_1")
dir.create(out_path, showWarnings = FALSE, recursive = TRUE)

# Page size (A4 portrait, inches)
page_width <- 8.27
page_height <- 11.69

# Side of the square panels (A, C, F, G, the height of H and of the per donor plot in I),
# in inches.
square_in <- 1.5

# Side of each UMAP in E (2 x 2 grid next to D), in inches. Sets the height of row 2.
umap_in <- 0.9

# Theme -------------------------------------------------------------------
# Copied from figure_1.R
# Based on my_theme() (scripts/misc/functions.R) base size 8
# and without the hard-coded small text sizes
fig_theme <- function() {
  ggplot2::theme_classic(base_size = 8) +
    ggplot2::theme(
      strip.background = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(hjust = 0.5),
      plot.subtitle = ggplot2::element_text(hjust = 0.5),
      plot.caption = ggplot2::element_text(hjust = 0.5),
      axis.text = ggplot2::element_text(color = "black"),
      axis.ticks = ggplot2::element_line(color = "black"),
      panel.background = ggplot2::element_rect(fill = "transparent"),
      plot.background = ggplot2::element_rect(fill = "transparent", color = NA),
      legend.background = ggplot2::element_rect(fill = "transparent", color = NA),
      legend.box.background = ggplot2::element_rect(fill = "transparent", color = NA)
    )
}

# Based on my_theme_void() (scripts/misc/functions.R)
fig_theme_void <- function() {
  ggplot2::theme_void(base_size = 8) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5),
      plot.background = ggplot2::element_rect(fill = "transparent", color = NA)
    )
}

#' Add a panel title, starting with the panel letter
#'
#' The letter is part of the title, so letter and title are on one line.
#'
#' @param p ggplot or wrapped patchwork element
#' @param tag panel letter, e.g. "A"
#' @param title panel title
#'
#' @returns p with a title
panel_title <- function(p, tag, title) {
  p +
    ggplot2::labs(title = paste0(tag, "    ", title)) +
    ggplot2::theme(plot.title = ggplot2::element_text(size = 10,
                                                      face = "bold", hjust = 0,
                                                      margin = ggplot2::margin(b = 4)),
                   plot.title.position = "plot")
}

# Height of a panel title, in inches (used for the row heights)
title_in <- 0.3

#' Fixed panel size
#'
#' Sets the size of the plotting area (without axes and legends), so panels
#' with this theme have the same size whatever their labels and legends.
#' Note: patchworks with fixed-size panels must not set widths/heights in plot_layout().
#'
#' @param width panel width in inches
#' @param height panel height in inches
#'
#' @returns ggplot2 theme
fixed_panel <- function(width = square_in, height = square_in) {
  ggplot2::theme(panel.widths = ggplot2::unit(width, "in"),
                 panel.heights = ggplot2::unit(height, "in"))
}

#' Size of a plot with fixed-size panels, in inches
#'
#' Must be called with the output device open (text sizes depend on the font).
#'
#' @param p ggplot or patchwork with fixed-size panels
#'
#' @returns named vector: w (width) and h (height)
size_in <- function(p) {
  g <- if (inherits(p, "patchwork")) patchwork::patchworkGrob(p) else ggplot2::ggplotGrob(p)
  c(w = grid::convertWidth(sum(g$widths), "in", valueOnly = TRUE),
    h = grid::convertHeight(sum(g$heights), "in", valueOnly = TRUE))
}

# Text size in geom_text, in pt converted to ggplot2 size units
text_size <- 6 / ggplot2::.pt

# Small legends, used in all panels with a legend
small_legend <- ggplot2::theme(legend.key.size = ggplot2::unit(0.25, "cm"),
                               legend.text = ggplot2::element_text(size = 6),
                               legend.title = ggplot2::element_text(size = 6))

# Axis labels: "cell_type" -> "Cell type"
label_sentence <- function(x) stringr::str_to_sentence(gsub("_", " ", x))

# Labels of my cell type annotations (and gene sets named after them).
# All other values: label_sentence().
my_labels <- c(stellate_quiescent = "Stellate Q",
               stellate_activated = "Stellate A",
               acinar_reg_plus    = "Acinar REG+",
               ductal_mucin       = "Ductal mucin",
               endothelial_islet  = "Endothelial islet",
               endothelial_acinar = "Endothelial acinar")

#' Labels for my cell types (axes, legends)
#'
#' @param x cell type or gene set names
#'
#' @returns character vector
label_my <- function(x) {
  x <- as.character(x)
  out <- label_sentence(x)
  hit <- x %in% names(my_labels)
  out[hit] <- my_labels[x[hit]]
  out
}

# Labeller for facets
labeller_my <- ggplot2::as_labeller(label_my)

# Save panel data ---------------------------------------------------------
manifest <- list()

#' Save the data behind a panel and add it to the manifest
#'
#' @param df data frame passed to ggplot
#' @param panel panel letter, e.g. "A"
#' @param description short description used in the file name
#' @param source_script path to the script the plot code was taken from
#'
#' @returns df, invisibly
save_panel <- function(df, panel, description, source_script) {
  file_name <- glue::glue("supplementary_figure_1_panel_{panel}_{description}.csv")

  df |>
    dplyr::mutate(dplyr::across(tidyselect::where(is.factor), as.character)) |>
    vroom::vroom_write(file.path(out_path, file_name), delim = ",")

  manifest[[length(manifest) + 1]] <<- tibble::tibble(
    panel = panel,
    data_file = file_name,
    source_script = source_script)

  invisible(df)
}

# Load --------------------------------------------------------------------
# All cells (incl. revoked donors) for panels H and I,
# not revoked donors only for panels B and J (as in the source scripts)
meta_all <- vroom::vroom(here::here("islet_cartography_scrna/data/annotate/files/obs.csv"),
                         col_select = c(barcode, data_status, cell_type,
                                        study_cell_annotation_harmonized,
                                        ic_id_study, ic_id_dataset, ic_id_donor_overall),
                         show_col_types = FALSE)

meta <- meta_all |>
  dplyr::filter(data_status == "not_revoked")

# Panel A: predicted sex --------------------------------------------------
# Source: islet_cartography_scrna/scripts/prepare_anndata/AD_determine_sex_and_clean_adata.ipynb
# (matplotlib/seaborn plot recreated in ggplot2 from the saved results file).
# The results file only has not revoked donors (subset in the notebook before saving).
#   male_score   = mean log1p(CPM) of the Y genes (RPS4Y1, EIF1AY, DDX3Y, KDM5D), per donor pseudobulk
#   female_score = log1p(CPM) of XIST
#   score        = male_score - female_score
src_a <- "islet_cartography_scrna/scripts/prepare_anndata/AD_determine_sex_and_clean_adata.ipynb"

# Thresholds used for the prediction in the notebook
m_high <- 1.9
m_low <- 0.6
f_high <- 1.7
f_low <- 1.4

sex_df <- vroom::vroom(
  here::here("islet_cartography_scrna/data/sex_predicted/files/sex_predicted_results.csv"),
  show_col_types = FALSE) |>
  dplyr::select(donor_id = ic_id_donor_overall, n_cells,
                xist_log1p_cpm = female_score,
                mean_y_gene_log1p_cpm = male_score,
                score, sex_recorded = sex_gender, sex_predicted) |>
  # as res.sort_values('sex_gender'): f plotted first, m on top
  dplyr::arrange(sex_recorded)

thresholds_df <- tibble::tibble(
  axis = c("mean_y_gene_log1p_cpm", "mean_y_gene_log1p_cpm", "xist_log1p_cpm", "xist_log1p_cpm"),
  threshold = c("m_high", "m_low", "f_high", "f_low"),
  value = c(m_high, m_low, f_high, f_low))

save_panel(sex_df, "A", "sex_scores", src_a)
save_panel(thresholds_df, "A", "sex_thresholds", src_a)

p_sex_scatter <- sex_df |>
  ggplot2::ggplot(ggplot2::aes(x = xist_log1p_cpm, y = mean_y_gene_log1p_cpm, colour = sex_recorded)) +
  ggplot2::geom_vline(xintercept = c(f_high, f_low), linetype = "dashed", colour = "#C2563A", linewidth = 0.3) +
  ggplot2::geom_hline(yintercept = c(m_high, m_low), linetype = "dashed", colour = "#3F7F93", linewidth = 0.3) +
  ggplot2::geom_point(size = 0.6) +
  ggplot2::scale_colour_manual(values = c(f = "#C2563A", m = "#3F7F93"),
                               labels = stringr::str_to_upper,
                               name = "Recorded\nsex") +
  ggplot2::labs(x = "XIST log1p(CPM)", y = "Mean Y-gene log1p(CPM)") +
  fig_theme() +
  small_legend +
  fixed_panel()

panel_a <- p_sex_scatter

# Panel B: cells per donor per study --------------------------------------
# Source: islet_cartography_scrna/scripts/meta_data_overview/AA_overview.R
# (section "Number of cell per donor study")
# Changed: x-axis title of the barplot is "Donors" (was "Cell per donor")
src_b <- "islet_cartography_scrna/scripts/meta_data_overview/AA_overview.R"

cells_per_donor_df <- meta |>
  dplyr::group_by(ic_id_study, ic_id_donor_overall) |>
  dplyr::tally() |>
  dplyr::group_by(ic_id_study) |>
  dplyr::mutate(n_donor = dplyr::n()) |>
  dplyr::ungroup() |>
  dplyr::select(study = ic_id_study, donor_id = ic_id_donor_overall,
                n_cells = n, n_donors_in_study = n_donor)

save_panel(cells_per_donor_df, "B", "cells_per_donor_study", src_b)

# rank study by median cells per donor
study_order <- cells_per_donor_df |>
  dplyr::group_by(study) |>
  dplyr::summarise(max = median(n_cells)) |>
  dplyr::ungroup() |>
  dplyr::arrange(max) |>
  dplyr::pull(study)

p_cells_box <- cells_per_donor_df |>
  ggplot2::ggplot(ggplot2::aes(x = n_cells, y = forcats::fct_relevel(study, study_order))) +
  ggplot2::geom_boxplot(ggplot2::aes(fill = n_donors_in_study), outlier.size = 0.3,
                        linewidth = 0.3, median.linewidth = 0.5) +
  ggplot2::scale_x_log10(
    breaks = scales::trans_breaks("log10", \(x) 10^x),
    labels = scales::trans_format("log10", scales::math_format(10^.x))
  ) +
  ggplot2::scale_fill_gradientn(colors = iridescent(5), name = "Donors") +
  ggplot2::scale_x_log10(breaks = scales::trans_breaks("log10", \(x) 10^x),
                         labels = scales::trans_format("log10", scales::math_format(10^.x))) +
  ggplot2::scale_y_discrete(labels = function(x) stringr::str_to_upper(x) |>
                              stringr::str_replace("_", " ")) +
  ggplot2::labs(y = "Study",
                x = "Cells per donor") +
  fig_theme() +
  ggplot2::coord_cartesian(clip = "off")

p_donor_bar <- cells_per_donor_df |>
  dplyr::distinct(study, n_donors_in_study) |>
  ggplot2::ggplot(ggplot2::aes(x = n_donors_in_study, y = forcats::fct_relevel(study, study_order),
                               fill = n_donors_in_study)) +
  ggplot2::geom_bar(stat = "identity") +
  ggplot2::scale_fill_gradientn(colors = iridescent(5), name = "Donors") +
  ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.05))) +
  ggplot2::labs(x = "Donors") +
  fig_theme() +
  ggplot2::coord_cartesian(clip = "off") +
  ggplot2::theme(axis.text.y = ggplot2::element_blank(),
                 axis.title.y = ggplot2::element_blank(),
                 axis.ticks.y = ggplot2::element_blank())

panel_b <- (p_cells_box + p_donor_bar) +
  patchwork::plot_layout(guides = "collect", widths = c(1, 0.3)) &
  small_legend &
  ggplot2::theme(panel.heights = ggplot2::unit(square_in, "in"))

# Panel C: variance explained by covariates (PCR) -------------------------
# Source: islet_cartography_scrna/scripts/integrate/plot_pca_regression.R
# Changed: text size from text_size; empirical p <= 1/10001 shown as *
src_c <- "islet_cartography_scrna/scripts/integrate/plot_pca_regression.R"

res <- vroom::vroom(here::here("islet_cartography_scrna/data/integrate/files/pcr_permutation_results.csv"),
                    show_col_types = FALSE)
perm_res <- vroom::vroom(here::here("islet_cartography_scrna/data/integrate/files/pcr_permutation_r2.csv"),
                         show_col_types = FALSE) |>
  dplyr::select(-1)

order_cov <- res |>
  dplyr::arrange(observed_r2) |>
  dplyr::pull(covariate)

pcr_df <- perm_res |>
  dplyr::mutate(permutation = dplyr::row_number()) |>
  tidyr::pivot_longer(-permutation, names_to = "covariate", values_to = "permuted_r2") |>
  dplyr::left_join(res, by = "covariate") |>
  # Report p as 0.0001 as this is the minial p you can get with 10.000 permutations
  dplyr::mutate(p_label = dplyr::if_else(empirical_p <= 1 / 10001, "*",
                                         paste0("p = ", format(empirical_p, digits = 2))))

save_panel(pcr_df, "C", "pcr_permutation", src_c)

panel_c <- pcr_df |>
  dplyr::mutate(covariate = factor(covariate, levels = order_cov)) |>
  ggplot2::ggplot(ggplot2::aes(x = permuted_r2, y = covariate)) +
  ggplot2::geom_boxplot(fill = "#CC8963", outlier.size = 0.3, linewidth = 0.3) +
  ggplot2::geom_point(data = ~.x |> dplyr::distinct(covariate, observed_r2),
                      ggplot2::aes(x = observed_r2, y = covariate), shape = 3, color = "#5875a5") +
  ggplot2::geom_text(data = ~.x |> dplyr::distinct(covariate, observed_r2, p_label),
                     ggplot2::aes(x = 10.5, y = covariate, label = p_label),
                     size = text_size) +
  ggplot2::scale_x_log10(breaks = scales::trans_breaks("log10", \(x) 10^x),
                         labels = scales::trans_format("log10", scales::math_format(10^.x))) +
  ggplot2::scale_y_discrete(labels = function(x) stringr::str_to_title(x) |>
                              stringr::str_replace_all("_", " ")) +
  ggplot2::labs(x = "Variance explained (PCR R²)", y = NULL) +
  fig_theme() +
  fixed_panel()

# Panel D: integration benchmark ------------------------------------------
# Source: islet_cartography_scrna/scripts/integrate/AH_plotting_benchmark.R (second pass)
src_d <- "islet_cartography_scrna/scripts/integrate/AH_plotting_benchmark.R"

# Define order
latent_order <- c('X_latent_2', 'scpoli_1000', 'scvi_1000', 'sysvi_1000', 'pca_1000')
metric_total_order <- c('Batch correction', 'Bio conservation', 'Total')
latent_labels <- c("X_latent_2" = "IC latent",
                   "scpoli_1000" = "scPoli",
                   "scvi_1000" = "scVI",
                   "sysvi_1000" = "sysVI",
                   "pca_1000" = "PCA")

per_variable <- vroom::vroom(
  here::here('islet_cartography_scrna/data/integrate/second_pass/files/benchmark_results_per_variable.csv'),
  col_select = c('metric', 'metric_type', 'variable', 'latent', 'score'),
  col_types = vroom::cols(
    metric = vroom::col_character(),
    metric_type = vroom::col_character(),
    variable = vroom::col_character(),
    latent = vroom::col_character(),
    score = vroom::col_double()
  ),
  .name_repair = snakecase::to_snake_case) |>
  # only the aggregate scores are plotted
  dplyr::filter(!metric_type %in% c("Batch correction", "Bio conservation"))

total <- vroom::vroom(
  here::here('islet_cartography_scrna/data/integrate/second_pass/files/benchmark_results_total.csv'),
  col_types = vroom::cols(
    latent = vroom::col_character(),
    metric = vroom::col_character(),
    score = vroom::col_double()
  ),
  .name_repair = snakecase::to_snake_case)

save_panel(per_variable, "D", "benchmark_scores_per_variable", src_d)
save_panel(total, "D", "benchmark_mean_scores", src_d)

p_bench_variable <- per_variable |>
  dplyr::mutate(latent = base::factor(latent, levels = rev(latent_order))) |>
  ggplot2::ggplot(ggplot2::aes(x = metric, y = latent)) +
  ggplot2::geom_point(ggplot2::aes(size = score, fill = score), color = "black", shape = 21, stroke = 0.2) +
  ggplot2::scale_fill_gradientn(colors = iridescent(5), limits = c(0, 1)) +
  ggplot2::scale_size("Score", range = c(0, 3)) +
  ggplot2::facet_wrap(~variable, nrow = 1, scales = "free_x",
                      labeller = ggplot2::as_labeller(c("cell_nuclei" = "Cell or\nnuclei",
                                                        "ic_id_donor_overall" = "IC ID\ndonor",
                                                        "ic_id_study_overall" = "IC ID\nstudy",
                                                        "library_prep" = "Library\npreparation"))) +
  ggplot2::labs(fill = "Score", size = "Score", title = "Scores per variable") +
  ggplot2::scale_x_discrete(labels = function(x) stringr::word(x, 1)) +
  ggplot2::scale_y_discrete(labels = latent_labels) +
  fig_theme() +
  ggplot2::theme(axis.title = ggplot2::element_blank(),
                 axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1),
                 panel.spacing = ggplot2::unit(0.1, "lines"))

p_bench_total <- total |>
  dplyr::mutate(latent = base::factor(latent, levels = rev(latent_order)),
                metric = base::factor(metric, levels = metric_total_order)) |>
  ggplot2::ggplot(ggplot2::aes(x = score, y = latent, fill = score)) +
  ggplot2::geom_bar(stat = 'identity') +
  ggplot2::scale_fill_gradientn(colors = iridescent(5), limits = c(0, 1)) +
  ggplot2::scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
  ggplot2::facet_wrap(~metric, nrow = 1, labeller = ggplot2::as_labeller(
    c("Batch correction" = "Batch",
      "Bio conservation" = "Bio",
      "Total" = "Total"))) +
  ggplot2::labs(fill = "Score",
                x = "Score",
                title = "Mean scores\nacross variables") +
  fig_theme() +
  ggplot2::theme(axis.text.y = ggplot2::element_blank(),
                 axis.title.y = ggplot2::element_blank(),
                 axis.ticks.y = ggplot2::element_blank(),
                 axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1),
                 legend.position = "none",
                 panel.spacing = ggplot2::unit(0.1, "lines"))

# legends (colour bar and point size) on the right, stacked vertically
panel_d <- (p_bench_variable + p_bench_total) +
  patchwork::plot_layout(guides = 'collect', widths = c(0.7, 0.3)) &
  small_legend &
  ggplot2::theme(legend.position = "right",
                 legend.box = "vertical")

# Panel E: UMAPs ----------------------------------------------------------
# Source: as panel C in islet_cartography_scrna/scripts/figures/figure_1.R
# (UMAP made with scanpy in
# islet_cartography_scrna/scripts/annotate/AF_marker_genes_deseq2_cell_type_between_unique_donor.ipynb).
# UMAP coordinates and obs columns are read directly from the h5ad file with rhdf5.
# In the h5ad file:
#   obsm/X_umap        UMAP coordinates (stored row-major, so R reads it as 2 x n_cells)
#   obs/_index         cell barcodes
#   obs/<column>       categorical: 'codes' (0-based integers, -1 = NA) + 'categories'
src_e <- "islet_cartography_scrna/scripts/figures/figure_1.R (panel C); islet_cartography_scrna/scripts/annotate/AF_marker_genes_deseq2_cell_type_between_unique_donor.ipynb"
h5ad_path <- here::here("islet_cartography_scrna/data/anndata/AH_combined.h5ad")

#' Read a categorical obs column from an h5ad file
#'
#' @param path path to the h5ad file
#' @param column name of the obs column
#'
#' @returns character vector, one value per cell
read_obs_category <- function(path, column) {
  codes <- rhdf5::h5read(path, paste0("obs/", column, "/codes"))
  categories <- rhdf5::h5read(path, paste0("obs/", column, "/categories"))
  out <- rep(NA_character_, length(codes))
  ok <- codes >= 0
  out[ok] <- as.character(categories)[as.integer(codes[ok]) + 1]
  out
}

umap <- rhdf5::h5read(h5ad_path, "obsm/X_umap")
barcodes <- rhdf5::h5read(h5ad_path, "obs/_index")

umap_df <- tibble::tibble(
  barcode = as.character(barcodes),
  umap_1 = as.numeric(umap[1, ]),
  umap_2 = as.numeric(umap[2, ]),
  cell_nuclei = read_obs_category(h5ad_path, "cell_nuclei"),
  study = read_obs_category(h5ad_path, "ic_id_study"),
  library_prep = read_obs_category(h5ad_path, "library_prep"),
  study_annotation_harmonized = read_obs_category(h5ad_path, "study_cell_annotation_harmonized")
)
rhdf5::h5closeAll()

stopifnot(nrow(umap) == 2,
          ncol(umap) == length(barcodes),
          !anyNA(umap_df))

save_panel(umap_df, "E", "umap_metadata", src_e)

# Colours
# Study: cols22, studies in numeric order (IC 1, IC 2, ...)
study_levels <- unique(umap_df$study)
study_levels <- study_levels[order(as.numeric(stringr::str_remove(study_levels, "ic_")))]
stopifnot(length(study_levels) <= length(cols22))
study_colors <- stats::setNames(cols22[seq_along(study_levels)], study_levels)

# Library preparation: cols25
library_levels <- sort(unique(umap_df$library_prep))
library_colors <- stats::setNames(cols25[seq_along(library_levels)], library_levels)

# Study annotation: same colour as the cell type of the same name (cell_type_colors,
# e.g. endothelial), else the broad cell type of the same name (cell_type_broad_colors,
# e.g. stellate), cols5 for labels without a matching cell type, grey for unknown/excluded
annotation_levels <- sort(unique(umap_df$study_annotation_harmonized))
annotation_cell_type <- intersect(annotation_levels, names(cell_type_colors))
annotation_broad <- setdiff(intersect(annotation_levels, names(cell_type_broad_colors)),
                            annotation_cell_type)
annotation_other <- setdiff(annotation_levels,
                            c(annotation_cell_type, annotation_broad, "unknown", "excluded"))
stopifnot(length(annotation_other) <= length(cols5))
annotation_colors <- c(cell_type_colors[annotation_cell_type],
                       cell_type_broad_colors[annotation_broad],
                       stats::setNames(cols5[seq_along(annotation_other)], annotation_other),
                       unknown = "grey80",
                       excluded = "grey50")

# Equal x and y ranges, so the UMAP keeps its aspect ratio in the square panel
umap_half_range <- max(diff(range(umap_df$umap_1)), diff(range(umap_df$umap_2))) / 2
umap_xlim <- mean(range(umap_df$umap_1)) + c(-umap_half_range, umap_half_range)
umap_ylim <- mean(range(umap_df$umap_2)) + c(-umap_half_range, umap_half_range)

#' UMAP of all cells coloured by one variable, legend on the side
#'
#' @param df umap_df
#' @param var column to colour by
#' @param title plot title
#' @param values named colour vector
#' @param labels legend labels (function or vector)
#' @param legend show the legend (one column, right of the UMAP)
#' @param back groups plotted first, so they are behind the other cells
#'
#' @returns ggplot object
umap_plot <- function(df, var, title, values, labels = ggplot2::waiver(), legend = TRUE,
                      back = NULL) {
  df |>
    dplyr::slice_sample(prop = 1) |>   # random plotting order, so no group is always on top
    # groups in `back` first (arrange is stable, so the random order is kept within groups)
    dplyr::arrange(!.data[[var]] %in% back) |>
    ggplot2::ggplot(ggplot2::aes(x = umap_1, y = umap_2, colour = .data[[var]])) +
    ggrastr::geom_point_rast(size = 0.01, raster.dpi = 300, shape = 16) +
    ggplot2::scale_colour_manual(values = values, breaks = names(values),
                                 labels = labels, name = NULL) +
    ggplot2::guides(colour = ggplot2::guide_legend(ncol = 1,
                                                   override.aes = list(size = 1.5))) +
    ggplot2::coord_cartesian(xlim = umap_xlim, ylim = umap_ylim) +
    ggplot2::labs(x = "UMAP 1", y = "UMAP 2", title = title) +
    fig_theme() +
    ggplot2::theme(axis.text = ggplot2::element_blank(),
                   axis.ticks = ggplot2::element_blank(),
                   legend.position = if (legend) "right" else "none",
                   legend.key.size = ggplot2::unit(0.2, "cm"),
                   legend.text = ggplot2::element_text(size = 5),
                   legend.margin = ggplot2::margin(0, 0, 0, 0)) +
    fixed_panel(width = umap_in, height = umap_in)
}

# 2 x 2 grid (next to D); all UMAPs are labelled on the plot instead of a legend.
# Axis titles only on the left column.
# Axis titles only on the first UMAP, so the four UMAPs fit the page width.
no_axis_titles <- ggplot2::theme(axis.title = ggplot2::element_blank())

# Labels at the median of each group's UMAP coordinates
# (as the cell type labels in panel C of figure_1.R), used instead of legends.
# Study: "IC 1", "IC 2", ...; study annotation: unknown and excluded are not labelled
cell_nuclei_labels <- umap_df |>
  dplyr::summarise(umap_1 = stats::median(umap_1),
                   umap_2 = stats::median(umap_2),
                   .by = cell_nuclei) |>
  dplyr::mutate(label = label_sentence(cell_nuclei))

library_labels <- umap_df |>
  dplyr::summarise(umap_1 = stats::median(umap_1),
                   umap_2 = stats::median(umap_2),
                   .by = library_prep) |>
  dplyr::mutate(label = library_prep)

study_labels <- umap_df |>
  dplyr::summarise(umap_1 = stats::median(umap_1),
                   umap_2 = stats::median(umap_2),
                   .by = study) |>
  dplyr::mutate(label = stringr::str_to_upper(study) |> stringr::str_replace("_", " "))

annotation_labels <- umap_df |>
  dplyr::filter(!study_annotation_harmonized %in% c("unknown", "excluded")) |>
  dplyr::summarise(umap_1 = stats::median(umap_1),
                   umap_2 = stats::median(umap_2),
                   .by = study_annotation_harmonized) |>
  dplyr::mutate(label = label_sentence(study_annotation_harmonized))

#' Text labels on a UMAP
#'
#' @param labels_df data frame with umap_1, umap_2 and label
#'
#' @returns ggrepel layer
umap_text <- function(labels_df) {
  ggrepel::geom_text_repel(data = labels_df,
                           ggplot2::aes(label = label),
                           colour = "black", size = 5 / ggplot2::.pt,
                           family = "Arial", min.segment.length = 0,
                           segment.size = 0.2, max.overlaps = Inf)
}

panel_e <- patchwork::wrap_plots(
  # cells in the back, so nuclei are on top
  umap_plot(umap_df, "cell_nuclei", "Cell or nuclei",
            c(cell = cols5[1], nuclei = cols5[2]), legend = FALSE,
            back = "cell") +
    umap_text(cell_nuclei_labels),
  umap_plot(umap_df, "study", "Study", study_colors, legend = FALSE) +
    umap_text(study_labels) +
    no_axis_titles,
  umap_plot(umap_df, "library_prep", "Library preparation", library_colors, legend = FALSE) +
    umap_text(library_labels),
  umap_plot(umap_df, "study_annotation_harmonized", "Study annotation",
            annotation_colors, legend = FALSE,
            back = c("unknown", "excluded")) +
    umap_text(annotation_labels) +
    no_axis_titles,
  ncol = 2)

# Panel F: UCell scores of canonical marker gene sets ---------------------
# Source: islet_cartography_scrna/scripts/marker_genes/canonical_marker_genes.R
# (heatmap "scaled_ucell_score")
src_f <- "islet_cartography_scrna/scripts/marker_genes/canonical_marker_genes.R"

ucell <- vroom::vroom(here::here("islet_cartography_scrna/data/annotate/files/ucell_canonical_genes.csv"),
                      show_col_types = FALSE) |>
  dplyr::rename(barcode = "...1") |>
  dplyr::rename(endothelial_islet = islet_endothelial,
                endothelial_acinar = acinar_endothelial)

# Calculate mean original score
orig_score <- ucell |>
  dplyr::group_by(cell_type) |>
  dplyr::summarise(dplyr::across(.cols = tidyselect::where(is.numeric), .fns = mean, .names = "{.col}")) |>
  dplyr::ungroup() |>
  tidyr::pivot_longer(tidyselect::where(is.numeric), names_to = "gene_set", values_to = paste0("orig_score"))

# Is this cell type's UCell score for this gene set higher than we'd expect by random chance?
# Permutation test
perm_score <- purrr::map(1:1000, function(i) {
  perm_test <- ucell |>
    dplyr::mutate(cell_type = sample(cell_type)) |>
    dplyr::summarise(
      dplyr::across(tidyselect::where(is.numeric), mean),
      .by = cell_type
    ) |>
    tidyr::pivot_longer(-cell_type, names_to = "gene_set", values_to = "perm_score")

  is_higher <- orig_score |>
    dplyr::left_join(perm_test, by = c("cell_type", "gene_set")) |>
    dplyr::transmute(is_higher = as.numeric(orig_score <= perm_score)) # drops all not newly made columns

  names(is_higher) <- paste0("is_higher_", i)
  return(is_higher)
}) |>
  dplyr::bind_cols()

# add ID columns
perm_score <- dplyr::bind_cols(orig_score |> dplyr::select(cell_type, gene_set, orig_score), perm_score)

# Calculate the global mean for each geneset
global_mean <- ucell |>
  dplyr::summarise(dplyr::across(.cols = tidyselect::where(is.numeric), .fns = mean, .names = "{.col}")) |>
  tidyr::pivot_longer(tidyselect::where(is.numeric), names_to = "gene_set", values_to = paste0("global_mean"))

# The star indicates gene lists, which have an fdr less than 0.05, and a difference between the original score and
# the global mean ucell score for a geneset, should be greater then 0.1.
# there by disregarding gene set scores that are already low in a specific cell type and therefore might become
# significant during the permutation test due to random change anyway.
ucell_test <- perm_score |>
  dplyr::left_join(global_mean, by = "gene_set") |>
  dplyr::filter(!gene_set %in% c("acinar_i", "acinar_reg", "acinar_s",
                                 "endothelial_acinar", "endothelial_islet",
                                 "stellate_a", "stellate_q")) |>
  dplyr::mutate(
    sum   = rowSums(dplyr::across(tidyselect::starts_with("is_higher"))),
    p_val = (sum + 1) / (1000 + 1),
    fdr = stats::p.adjust(p_val, method = "BH"),
    diff = orig_score - global_mean) |>
  dplyr::group_by(gene_set) |>
  dplyr::mutate(scaled = (orig_score - min(orig_score)) / (max(orig_score) - min(orig_score)),
                star = dplyr::if_else(fdr <= 0.05 & diff >= 0.1, "*", "")) |>
  dplyr::ungroup() |>
  dplyr::select(cell_type, gene_set, orig_score, global_mean, diff, scaled, sum, p_val, fdr, star)

save_panel(ucell_test |>
             dplyr::rename(mean_ucell_score = orig_score,
                           global_mean_ucell_score = global_mean,
                           scaled_ucell_score = scaled,
                           n_permutations_higher_or_equal = sum),
           "F", "ucell_canonical_gene_sets", src_f)

panel_f <- ucell_test |>
  ggplot2::ggplot(ggplot2::aes(y = cell_type, x = gene_set, fill = scaled)) +
  ggplot2::geom_tile() +
  ggplot2::geom_text(ggplot2::aes(label = star), color = "white", size = 8 / ggplot2::.pt, vjust = 0.75) +
  ggplot2::scale_fill_gradientn(colors = iridescent(5), limits = c(0, 1)) +
  ggplot2::scale_x_discrete(labels = label_my, expand = c(0, 0)) +
  ggplot2::scale_y_discrete(labels = label_my, expand = c(0, 0)) +
  ggplot2::labs(y = "Cell type",
                x = "Gene set",
                fill = "UCell score\n(min-max\ncolumns)") +
  fig_theme() +
  small_legend +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5),
                 axis.text = ggplot2::element_text(size = 6)) +
  fixed_panel()

# Panel G: annotation agreement -------------------------------------------
# Source: islet_cartography_scrna/scripts/annotate/AH_annotation_agreement.R (section "cell type")
src_g <- "islet_cartography_scrna/scripts/annotate/AH_annotation_agreement.R"

# remove cells labeled as "excluded or unknown"
meta_flt <- meta_all |>
  dplyr::filter(!study_cell_annotation_harmonized %in% c("unknown", "excluded"))

confusion <- meta_flt |>
  dplyr::count(cell_type,
               study_cell_annotation_harmonized,
               name = "n") |>
  tidyr::complete(
    cell_type,
    study_cell_annotation_harmonized,
    fill = list(n = 0)
  ) |>
  dplyr::group_by(cell_type) |>
  dplyr::mutate(pct = n / sum(n)) |>
  dplyr::ungroup()

save_panel(confusion |>
             dplyr::rename(study_annotation = study_cell_annotation_harmonized,
                           n_cells = n,
                           fraction_of_cell_type = pct),
           "G", "annotation_agreement_cell_type", src_g)

# of the cells I labeled X, what fraction were called Y by the study
panel_g <- confusion |>
  ggplot2::ggplot(ggplot2::aes(x = study_cell_annotation_harmonized, y = cell_type, fill = pct)) +
  ggplot2::geom_tile(color = "white") +
  ggplot2::scale_fill_gradientn(colors = iridescent(5), limits = c(0, 1),
                                breaks = c(0, 0.5, 1)) +
  ggplot2::labs(
    x = "Study annotation",
    y = "Cell type",
    fill = "Fraction of\ncell type"
  ) +
  ggplot2::scale_y_discrete(labels = label_my, expand = c(0, 0)) +
  ggplot2::scale_x_discrete(labels = label_sentence, expand = c(0, 0)) +
  fig_theme() +
  small_legend +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5),
                 axis.text = ggplot2::element_text(size = 6),
                 legend.position = "right") +
  fixed_panel()

# Panel H: cells without a study label ------------------------------------
# Source: islet_cartography_scrna/scripts/annotate/AH_annotation_agreement.R (section "% of not labled cells")
# Changed: y-axis title "Fraction of cells not labelled" (was "Fraction of unknown cells";
# the fraction includes both unknown and excluded cells); panel wider than square_in
# (it takes the rest of its row, set in "Combine panels"), so the dataset labels do not overlap
src_h <- src_g

dataset_order <- meta |>
  dplyr::distinct(ic_id_dataset) |>
  dplyr::mutate(rank = as.numeric(stringr::str_remove(ic_id_dataset, "ic_"))) |>
  dplyr::arrange(rank) |>
  dplyr::pull(ic_id_dataset)

#  Calculate % of unlabeled cells
not_anno <- meta_all |>
  dplyr::mutate(not_annotated = dplyr::if_else(study_cell_annotation_harmonized %in% c("unknown", "excluded"),
                                               "no_anno", "anno")) |>
  dplyr::group_by(not_annotated, ic_id_dataset) |>
  dplyr::tally() |>
  dplyr::group_by(ic_id_dataset) |>
  dplyr::mutate(perc = (n / sum(n)),
                ic_id_dataset = factor(ic_id_dataset, levels = dataset_order)) |>
  dplyr::ungroup() |>
  dplyr::filter(not_annotated == "no_anno")

save_panel(not_anno |>
             dplyr::select(dataset = ic_id_dataset, n_cells_not_labelled = n,
                           fraction_not_labelled = perc),
           "H", "fraction_not_labelled", src_h)

label_ic <- function(x) stringr::str_to_upper(x) |> stringr::str_replace("_", " ")

panel_h <- not_anno |>
  ggplot2::ggplot(ggplot2::aes(x = ic_id_dataset, y = perc)) +
  ggplot2::geom_bar(stat = "identity") +
  ggplot2::scale_x_discrete(labels = label_ic) +
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.05))) +
  ggplot2::labs(
    x = "Dataset",
    y = "Fraction of cells not labelled") +
  fig_theme() +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6)) +
  fixed_panel()

# Panel I: cell type annotation per donor ---------------------------------
# Source: islet_cartography_scrna/scripts/meta_data_overview/AA_overview.R
# (section "cell type annotation per donor")
# Changed: fixed panel sizes (per donor plot square), cell type legend in one column
src_i <- src_b

## Overall percentage ----
overall_df <- meta |>
  dplyr::group_by(cell_type) |>
  dplyr::summarise(n = dplyr::n()) |>
  dplyr::ungroup() |>
  dplyr::mutate(total = sum(n),
                pct = n / total)

save_panel(overall_df |>
             dplyr::rename(n_cells = n, total_cells = total, fraction = pct),
           "I", "cell_type_overall", src_i)

n_cells_donor <- meta |>
  dplyr::group_by(ic_id_donor_overall) |>
  dplyr::summarise(n = dplyr::n()) |>
  dplyr::ungroup() |>
  dplyr::arrange(dplyr::desc(n)) |>
  dplyr::mutate(rank = dplyr::row_number())

per_donor_df <- meta |>
  dplyr::group_by(cell_type, ic_id_donor_overall) |>
  dplyr::summarise(n = dplyr::n(), .groups = "drop") |>
  dplyr::group_by(ic_id_donor_overall) |>
  dplyr::mutate(total = sum(n),
                pct = n / total) |>
  dplyr::ungroup() |>
  dplyr::left_join(n_cells_donor |> dplyr::select(ic_id_donor_overall, rank),
                   by = "ic_id_donor_overall")

save_panel(per_donor_df |>
             dplyr::select(donor_id = ic_id_donor_overall, donor_rank = rank, cell_type,
                           n_cells = n, total_cells_donor = total, fraction = pct),
           "I", "cell_type_per_donor", src_i)

# Width of the overall bar and height of the total cells bar, in inches
overall_bar_in <- 0.12
total_cells_in <- 0.35

p_overall <- overall_df |>
  ggplot2::ggplot(ggplot2::aes(x = "x", y = pct, fill = cell_type)) +
  ggplot2::geom_bar(stat = "identity") +
  ggplot2::scale_fill_manual(values = cell_type_colors, labels = label_my, name = "Cell type") +
  ggplot2::scale_y_continuous(expand = c(0, 0)) +
  ggplot2::labs(y = "Fraction of cells") +
  fig_theme() +
  ggplot2::theme(axis.title.x = ggplot2::element_blank(),
                 axis.ticks.x = ggplot2::element_blank(),
                 axis.text.x = ggplot2::element_blank(),
                 plot.margin = ggplot2::margin(5.5, 0, 5.5, 5.5)) +
  fixed_panel(width = overall_bar_in)

p_total_cells <- n_cells_donor |>
  ggplot2::ggplot(ggplot2::aes(x = forcats::fct_reorder(ic_id_donor_overall, rank), y = n)) +
  ggplot2::geom_bar(stat = "identity", width = 1) +
  # axis on the right, so it does not push the per donor bars away from the overall bar
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.05)),
                              breaks = scales::pretty_breaks(2),
                              position = "right") +
  ggplot2::labs(y = "Total\ncells") +
  fig_theme() +
  ggplot2::theme(axis.title.x = ggplot2::element_blank(),
                 axis.ticks.x = ggplot2::element_blank(),
                 axis.text.x = ggplot2::element_blank(),
                 plot.margin = ggplot2::margin(5.5, 5.5, 5.5, 0))

p_per_donor <- per_donor_df |>
  ggplot2::ggplot(ggplot2::aes(x = forcats::fct_relevel(ic_id_donor_overall,
                                                        n_cells_donor$ic_id_donor_overall),
                               y = pct, fill = cell_type)) +
  ggplot2::geom_bar(stat = "identity", width = 1) +
  ggplot2::scale_fill_manual(values = cell_type_colors, labels = label_my, name = "Cell type") +
  ggplot2::scale_y_continuous(expand = c(0, 0)) +
  ggplot2::labs(x = "Donor") +
  fig_theme() +
  ggplot2::theme(
    axis.text.x = ggplot2::element_blank(),
    axis.ticks.x = ggplot2::element_blank(),
    axis.text.y = ggplot2::element_blank(),
    axis.ticks.y = ggplot2::element_blank(),
    axis.title.y = ggplot2::element_blank(),
    plot.margin = ggplot2::margin(5.5, 5.5, 5.5, 0))

# check that axis order is the same
stopifnot(identical(ggplot2::ggplot_build(p_total_cells)$layout$panel_params[[1]]$x$get_labels(),
                    ggplot2::ggplot_build(p_per_donor)$layout$panel_params[[1]]$x$get_labels()))

#' Panel I with a given width of the per donor plot
#'
#' 2 x 2 grid: (empty, total cells) over (overall, per donor).
#' No widths/heights in plot_layout(): the fixed panel sizes set them.
#' The per donor plot is square_in high; its width is set in "Combine panels",
#' so I takes the whole last row.
#'
#' @param width width of the per donor (and total cells) plot, in inches
#'
#' @returns patchwork
build_panel_i <- function(width) {
  (patchwork::plot_spacer() +
     (p_total_cells + fixed_panel(width = width, height = total_cells_in)) +
     p_overall +
     (p_per_donor + fixed_panel(width = width, height = square_in)) +
     patchwork::plot_layout(ncol = 2, guides = "collect")) &
    ggplot2::guides(fill = ggplot2::guide_legend(ncol = 1)) &
    small_legend
}

# Combine panels ----------------------------------------------------------
# Row 1: A | B | C
# Row 2: D | E (four UMAPs, 2 x 2)
# Row 3: F | G | H
# Row 4: I (full width)
# Panels with fixed-size squares (A, C, E, F, G) get the width and height they need,
# measured with the output device open (text sizes depend on the font);
# B and D fill the rest of their row, H is made as wide as the rest of row 3,
# I as wide as row 4. Nested patchworks are wrapped, so each panel gets its own title space.
grDevices::cairo_pdf(file.path(out_path, "supplementary_figure_1.pdf"),
                     width = page_width,
                     height = page_height,
                     family = "Arial")

# usable page width (small margin on each side; the plots have their own margins)
usable_width <- page_width - 0.1
tight_sides <- ggplot2::theme(plot.margin = ggplot2::margin(5.5, 1, 5.5, 1))
panel_a <- panel_a + tight_sides
panel_b <- panel_b + tight_sides
panel_c <- panel_c + tight_sides
panel_f <- panel_f + tight_sides
panel_g <- panel_g + tight_sides
panel_h <- panel_h + tight_sides
size <- purrr::map(list(A = panel_a, C = panel_c, E = panel_e, F = panel_f,
                        G = panel_g), size_in)

# H: measure the parts around the plot (axes), then give the plot the rest of row 3
h_other_in <- size_in(panel_h)[["w"]] - square_in
h_width <- usable_width - size$F[["w"]] - size$G[["w"]] - h_other_in - 0.05
panel_h <- panel_h + fixed_panel(width = h_width, height = square_in)
size$H <- size_in(panel_h)

# I: measure the parts around the per donor plot (axis, overall bar, legend),
# then give the per donor plot the rest of row 4
i_other_in <- size_in(build_panel_i(square_in))[["w"]] - square_in
i_width <- usable_width - i_other_in - 0.05
panel_i <- build_panel_i(i_width)
size$I <- size_in(panel_i)

#' Wrap a panel and add its title
#'
#' @param p ggplot or patchwork
#' @param tag panel letter
#' @param title panel title
#'
#' @returns wrapped patchwork element with title
wrap_panel <- function(p, tag, title) {
  patchwork::wrap_elements(plot = p) |>
    panel_title(tag, title) +
    ggplot2::theme(plot.margin = ggplot2::margin(2, 2, 2, 2))
}

row_1 <- patchwork::wrap_plots(
  wrap_panel(panel_a, "A", "Predicted sex"),
  wrap_panel(panel_b, "B", "Cells per donor"),
  wrap_panel(panel_c, "C", "Technical covariates"),
  nrow = 1,
  widths = c(size$A[["w"]], usable_width - size$A[["w"]] - size$C[["w"]], size$C[["w"]]))

row_2 <- patchwork::wrap_plots(
  wrap_panel(panel_d, "D", "Integration benchmark"),
  wrap_panel(panel_e, "E", "UMAP"),
  nrow = 1,
  widths = c(usable_width - size$E[["w"]], size$E[["w"]]))

row_3 <- patchwork::wrap_plots(
  wrap_panel(panel_f, "F", "Canonical marker gene sets"),
  wrap_panel(panel_g, "G", "Agreement with study annotation"),
  wrap_panel(panel_h, "H", "Cells not labelled"),
  nrow = 1,
  widths = c(size$F[["w"]], size$G[["w"]], size$H[["w"]]))

row_4 <- wrap_panel(panel_i, "I", "Cell types per donor")

row_heights <- c(max(size$A[["h"]], size$C[["h"]]),
                 size$E[["h"]],
                 max(size$F[["h"]], size$G[["h"]], size$H[["h"]]),
                 size$I[["h"]]) + title_in

# Warn if the fixed-size panels do not fit the page (then lower square_in)
if (size$E[["w"]] > usable_width - 3) {
  warning("Row 2 leaves less than 3 in for panel D. Lower umap_in.")
}
if (size$A[["w"]] + size$C[["w"]] > usable_width - 2) {
  warning("Row 1 leaves less than 2 in for panel B. Lower square_in.")
}
# 25 datasets, one 6 pt label each, need about 2.1 in
if (h_width < 2.1) {
  warning("Panel H is ", round(h_width, 2), " in wide; the dataset labels may overlap. ",
          "Lower square_in.")
}
if (sum(row_heights) > page_height) {
  warning("The rows are ", round(sum(row_heights), 2), " in high (page ", page_height,
          " in). Lower square_in.")
}

# Space left on the page goes to an empty row at the bottom,
# so the rows keep the heights they need (D is not stretched)
leftover_in <- max(page_height - sum(row_heights) - 0.1, 0.01)

supplementary_figure_1 <- patchwork::wrap_plots(row_1, row_2, row_3, row_4,
                                                patchwork::plot_spacer(),
                                                ncol = 1, heights = c(row_heights, leftover_in))

# Save --------------------------------------------------------------------
print(supplementary_figure_1, newpage = FALSE)
dev.off()

manifest |>
  purrr::list_rbind() |>
  vroom::vroom_write(file.path(out_path, "supplementary_figure_1_manifest.csv"), delim = ",")

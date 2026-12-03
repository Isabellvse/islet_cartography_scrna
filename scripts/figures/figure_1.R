# Description -------------------------------------------------------------
# Disclaimer: This script was drafted with CLAUDE, based on my previous scripts
# After wards the script was manually run and inspected and run by me.
# Adjusting code and comments where it is necessary

# Figure 1: atlas summary, cell type annotation, robust marker genes and
# cell type proportions in T2D.
#
# Panels
#   A  Atlas summary: heatmap of donor metadata (study, dataset, disease, HbA1c, BMI,
#      age, sex, ethnicity, platform, material), one column per donor, legends to the right
#   B  Donor characteristics: donors per disease group, sex and ethnicity per disease group,
#      and age, BMI and HbA1c per disease group (boxplots with significance stars,
#      pairwise Wilcoxon tests, Holm-adjusted, * = adjusted p <= 0.05)
#   C  UMAP of all cells, coloured and labelled by cell type
#      (read directly from data/anndata/AH_combined.h5ad with rhdf5)
#   D  Robust marker genes: top 4 markers per broad cell type (left) and per
#      cell subtype vs its partner subtype (right), as dot plots
#      (size = % cells expressing, colour = pooled log2 fold change)
#   E  IAPP in beta cells vs other cell types: meta-analysis forest plot and
#      leave-one-out forest plot
#   F  Cell type proportions: pooled log odds ratio of each broad cell type in
#      T2D vs ND (random-effects meta-analysis), with the number of datasets per cell type
#
# Plot code is copied from the source scripts named above each panel; no analysis
# scripts are sourced. set_up.R is only sourced for the library path and the shared
# colour palettes. The age test in panel B is run in this script (code copied from
# AA_overview.R), as meta_data_overview/AA_overview.R only tests BMI and HbA1c.
#
# Inputs (besides the h5ad file)
#   data/annotate/files/obs.csv
#   data/meta_data_overview/files/blood_and_bmi_statistical_test.csv
#   data/marker_genes/cell_type_broad/ and cell_type_between/ (robust_markers, meta_pooled,
#     meta_forest, meta_forest_loo)
#   data/annotate/deseq_onevsother_broad_unique/ and deseq_onevsother_unique_between/
#     (percentage_of_genes_expressed.csv)
#   data/cell_type_proportions/files/meta_analysis_nd_t2d.csv
#     (run cell_type_proportions.R first)
#
# Outputs (data/figures/figure_1/)
#   figure_1.pdf                  the figure, A4 portrait, cairo_pdf, Arial
#   figure_1_panel_<X>_<description>.csv  the data behind each panel, to replot it
#   figure_1_manifest.csv               panel, data file and source script for each csv

# in terminal: Rscript islet_cartography_scrna/scripts/figures/figure_1.R

# Setup -------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
set.seed(1000)
vik <- khroma::color("vik")

out_path <- here::here("islet_cartography_scrna/data/figures/figure_1")
dir.create(out_path, showWarnings = FALSE, recursive = TRUE)

# Colour scale in the dot plots is capped at +/- te_cap
te_cap <- 6

# Gene shown in panel E
forest_gene <- "IAPP"
forest_cell_type <- "beta"

# Theme -------------------------------------------------------------------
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

# Text size in geom_text, in pt converted to ggplot2 size units
text_size <- 6 / ggplot2::.pt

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
  file_name <- glue::glue("figure_1_panel_{panel}_{description}.csv")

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
# Donor-level panels: exclude revoked samples (HPAP-088, HPAP-090 10x)
meta <- vroom::vroom(here::here("islet_cartography_scrna/data/annotate/files/obs.csv"),
                     show_col_types = FALSE) |>
  dplyr::filter(data_status == "not_revoked")

# Panel A: heatmap overview -----------------------------------------------
# Source: islet_cartography_scrna/scripts/meta_data_overview/AA_overview.R
src_a <- "islet_cartography_scrna/scripts/meta_data_overview/AA_overview.R"

meta_donor <- meta |>
  dplyr::select(ic_id_donor_overall, ic_id_study, ic_id_dataset,
                disease_hba1c, sex_predicted, age_years, bmi, hba_1_c_percent,
                ethnicity_broad_harmonized, cell_nuclei, platform) |>
  dplyr::distinct() |>
  dplyr::mutate(ethnicity_broad_harmonized = dplyr::case_when(ethnicity_broad_harmonized == "of_european_descent" ~ "EU",
                                                              ethnicity_broad_harmonized == "of_african_descent" ~ "AF",
                                                              ethnicity_broad_harmonized == "of_latin_american_hispanic_descent" ~ "LH",
                                                              ethnicity_broad_harmonized == "of_asian_descent" ~ "AS",
                                                              .default = NA),
                platform = dplyr::case_when(platform == "plate_barcode" ~ "plate",
                                            .default = as.character(platform)))

# Donor order
donor_order <- meta_donor |>
  dplyr::arrange(
    ic_id_study,
    ic_id_dataset,
    disease_hba1c,
    hba_1_c_percent,
    bmi,
    age_years,
    sex_predicted
  ) |>
  dplyr::distinct(ic_id_donor_overall, .keep_all = TRUE) |>
  dplyr::pull(ic_id_donor_overall)

# Data behind the heatmap (one row per donor x dataset x material x platform)
heatmap_df <- meta_donor |>
  dplyr::mutate(donor_order = match(ic_id_donor_overall, donor_order)) |>
  dplyr::arrange(donor_order) |>
  dplyr::select(donor_id = ic_id_donor_overall, donor_order,
                study = ic_id_study, dataset = ic_id_dataset,
                disease = disease_hba1c, hba1c_percent = hba_1_c_percent,
                bmi, age_years, sex = sex_predicted,
                ethnicity = ethnicity_broad_harmonized,
                platform, material = cell_nuclei)

save_panel(heatmap_df, "A", "metadata_heatmap", src_a)

# Copied from tile_row() in scripts/misc/functions.R.
# Changed: legend kept (with the row label as title), so the legends can be
# collected under the heatmap instead of being saved in a separate file.
tile_row <- function(data, fill_var, y_label, legend = TRUE) {
  data |>
    dplyr::distinct(donor_id, {{ fill_var }}) |>
    dplyr::mutate(donor_id = factor(donor_id, levels = donor_order)) |>
    ggplot2::ggplot(ggplot2::aes(x = donor_id, y = 1, fill = {{ fill_var }})) +
    ggplot2::geom_tile(color = NA) +
    ggplot2::labs(y = y_label, fill = y_label) +
    fig_theme() +
    ggplot2::theme(
      axis.text = ggplot2::element_blank(),
      axis.title.x = ggplot2::element_blank(),
      axis.title.y = ggplot2::element_text(angle = 0, vjust = 0.5, hjust = 1),
      axis.ticks = ggplot2::element_blank(),
      axis.line = ggplot2::element_blank(),
      legend.position = if (legend) "right" else "none"
    )
}

# Copied from the dataset / material / platform plots in AA_overview.R
# (stacked bar per donor, for donors in more than one dataset)
fill_row <- function(data, fill_var, y_label, values, legend = TRUE) {
  data |>
    dplyr::count(donor_id, {{ fill_var }}) |>
    dplyr::mutate(donor_id = factor(donor_id, levels = donor_order)) |>
    ggplot2::ggplot(ggplot2::aes(x = donor_id, y = n, fill = {{ fill_var }})) +
    ggplot2::geom_col(position = "fill", width = 1, color = NA, linewidth = 0.3) +
    ggplot2::labs(y = y_label, fill = y_label) +
    ggplot2::scale_fill_manual(values = values, guide = if (legend) "legend" else "none") +
    fig_theme() +
    ggplot2::theme(
      axis.text = ggplot2::element_blank(),
      axis.title.x = ggplot2::element_blank(),
      axis.title.y = ggplot2::element_text(angle = 0, vjust = 0.5, hjust = 1),
      axis.ticks = ggplot2::element_blank(),
      axis.line = ggplot2::element_blank(),
      legend.position = if (legend) "right" else "none"
    )
}

# Study and dataset IDs have 22/25 colours with no meaning to the reader,
# so their legends are left out (the IDs are in the panel A csv)
study    <- tile_row(heatmap_df, study, "Study", legend = FALSE) + ggplot2::scale_fill_manual(values = cols22, guide = "none")
dataset  <- fill_row(heatmap_df, dataset, "Dataset", values = cols25, legend = FALSE)
disease  <- tile_row(heatmap_df, disease, "Disease") +
  ggplot2::scale_fill_manual(values = disease_color, labels = stringr::str_to_upper)
hba      <- tile_row(heatmap_df, hba1c_percent, "HbA1c (%)") + ggplot2::scale_fill_gradient(low = "white", high = "#FF5F1F")
bmi      <- tile_row(heatmap_df, bmi, "BMI") + ggplot2::scale_fill_gradient(low = "white", high = "#FF5F1F")
age      <- tile_row(heatmap_df, age_years, "Age (years)") + ggplot2::scale_fill_gradient(low = "white", high = "#5D3FD3")
sex      <- tile_row(heatmap_df, sex, "Sex") +
  ggplot2::scale_fill_manual(values = c("#C2563A", "#3F7F93"), labels = stringr::str_to_upper)
eth      <- tile_row(heatmap_df, ethnicity, "Ethnicity") + ggplot2::scale_fill_manual(values = cols5)
platform <- fill_row(heatmap_df, platform, "Platform", values = cols5)
cell_nuc <- fill_row(heatmap_df, material, "Material", values = cols5)

# Heatmap without legends
heatmap_a <- (study / dataset / disease / hba / bmi / age / sex / eth / platform / cell_nuc) &
  ggplot2::theme(
    plot.margin = ggplot2::margin(1, 1, 1, 1),
    panel.spacing = ggplot2::unit(0, "lines"),
    legend.position = "none"
  )

#' Extract the legend of one heatmap row
#'
#' Legend keys horizontal, labels below the keys, title above.
#'
#' @param p ggplot from tile_row() or fill_row()
#'
#' @returns legend grob
get_legend_grob <- function(p) {
  g <- ggplot2::ggplotGrob(
    p + ggplot2::theme(legend.position = "right",
                       legend.direction = "horizontal",
                       legend.text.position = "bottom",
                       legend.title.position = "top",
                       legend.key.size = ggplot2::unit(0.3, "cm")))
  g$grobs[[which(g$layout$name == "guide-box-right")]]
}

# Legends in a grid (3 per row), so they wrap instead of stacking into the panels below
legends_a <- list(disease, hba, bmi, age, sex, eth, platform, cell_nuc) |>
  purrr::map(get_legend_grob) |>
  patchwork::wrap_plots(ncol = 3)

panel_a <- heatmap_a | legends_a
panel_a <- panel_a + patchwork::plot_layout(widths = c(1.8, 1))

# Panel B: summarised metadata --------------------------------------------
# Source: islet_cartography_scrna/scripts/meta_data_overview/AA_overview.R
# (section "barplots and boxplots")
src_b <- src_a

# One row per donor for the summaries
donor_summary <- meta_donor |>
  dplyr::distinct(ic_id_donor_overall, disease_hba1c, sex_predicted,
                  ethnicity_broad_harmonized, age_years, bmi, hba_1_c_percent)

## Barplots ----
bar_df <- dplyr::bind_rows(
  donor_summary |>
    dplyr::count(disease_hba1c) |>
    dplyr::mutate(variable = "disease",
                  level = disease_hba1c,
                  percent = n / sum(n)),
  donor_summary |>
    dplyr::filter(!is.na(sex_predicted)) |>
    dplyr::count(disease_hba1c, level = sex_predicted) |>
    dplyr::mutate(variable = "sex", percent = n / sum(n), .by = disease_hba1c),
  donor_summary |>
    dplyr::filter(!is.na(ethnicity_broad_harmonized)) |>
    dplyr::count(disease_hba1c, level = ethnicity_broad_harmonized) |>
    dplyr::mutate(variable = "ethnicity", percent = n / sum(n), .by = disease_hba1c)
) |>
  dplyr::select(variable, disease = disease_hba1c, level, n_donors = n, percent_of_disease_group = percent)

save_panel(bar_df, "B", "metadata_barplots", src_b)

bar_plot <- function(var, title, values, fill_by_disease = FALSE) {
  df <- bar_df |> dplyr::filter(variable == var)
  fill_col <- if (fill_by_disease) "disease" else "level"

  df |>
    ggplot2::ggplot(ggplot2::aes(x = disease, y = percent_of_disease_group,
                                 fill = .data[[fill_col]])) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.9)) +
    ggplot2::geom_text(ggplot2::aes(label = n_donors),
                       position = ggplot2::position_dodge(width = 0.9),
                       vjust = -0.4, size = text_size) +
    ggplot2::scale_fill_manual(values = values, name = NULL) +
    ggplot2::scale_x_discrete(labels = stringr::str_to_upper) +
    ggplot2::scale_y_continuous(labels = scales::percent,
                                expand = ggplot2::expansion(mult = c(0, 0.12))) +
    ggplot2::labs(x = NULL, y = "Donors", title = title) +
    fig_theme()
}

p_disease <- bar_plot("disease", "Disease", disease_color, fill_by_disease = TRUE) +
  ggplot2::theme(legend.position = "none")
p_sex <- bar_plot("sex", "Sex", c(f = "#C2563A", m = "#3F7F93")) +
  ggplot2::scale_fill_manual(values = c(f = "#C2563A", m = "#3F7F93"),
                             labels = stringr::str_to_upper, name = NULL) +
  ggplot2::theme(axis.title.y = ggplot2::element_blank())
p_eth <- bar_plot("ethnicity", "Ethnicity", cols5) +
  ggplot2::theme(axis.title.y = ggplot2::element_blank())

## Boxplots ----
num_df <- donor_summary |>
  dplyr::select(donor_id = ic_id_donor_overall, disease = disease_hba1c,
                age_years, bmi, hba1c_percent = hba_1_c_percent) |>
  tidyr::pivot_longer(c(age_years, bmi, hba1c_percent),
                      names_to = "variable", values_to = "value") |>
  dplyr::filter(!is.na(value))

save_panel(num_df, "B", "metadata_boxplots", src_b)

box_plot <- function(var, title) {
  df <- num_df |> dplyr::filter(variable == var)
  n_df <- dplyr::count(df, disease)

  df |>
    ggplot2::ggplot(ggplot2::aes(x = disease, y = value, fill = disease)) +
    ggplot2::geom_boxplot(outlier.size = 0.1) +
    ggplot2::geom_text(data = n_df,
                       ggplot2::aes(x = disease, y = 0, label = n),
                       inherit.aes = FALSE, size = text_size, vjust = 1.2) +
    ggplot2::expand_limits(y = 0) +
    ggplot2::scale_y_continuous(breaks = scales::pretty_breaks(5),
                                expand = ggplot2::expansion(mult = c(0.1, 0.05))) +
    ggplot2::scale_x_discrete(labels = stringr::str_to_upper) +
    ggplot2::scale_fill_manual(values = disease_color) +
    ggplot2::labs(x = NULL, y = NULL, title = title) +
    fig_theme() +
    ggplot2::theme(legend.position = "none")
}

## Statistical tests ----
# BMI and HbA1c: pairwise Wilcoxon tests (Holm-adjusted) saved by AA_overview.R
# (data/meta_data_overview/files/blood_and_bmi_statistical_test.csv).
# Age is not tested in AA_overview.R, so the same test is run here, with the code copied
# from AA_overview.R (donor-level data, rstatix::wilcox_test, default Holm adjustment).
saved_tests <- vroom::vroom(
  here::here("islet_cartography_scrna/data/meta_data_overview/files/blood_and_bmi_statistical_test.csv"),
  delim = "\t", show_col_types = FALSE) |>
  dplyr::filter(test_type == "pairwise") |>
  dplyr::mutate(variable = dplyr::case_when(name == "hba_1_c_percent" ~ "hba1c_percent",
                                            .default = name),
                test_source = "AA_overview.R (blood_and_bmi_statistical_test.csv)")

age_test <- meta |>
  dplyr::select(ic_id_donor_overall, age_years, disease_hba1c) |>
  dplyr::distinct() |>
  dplyr::filter(!is.na(age_years)) |>
  dplyr::mutate(disease_hba1c = factor(disease_hba1c, levels = c("nd", "pre", "t2d"))) |>
  rstatix::wilcox_test(age_years ~ disease_hba1c) |>
  dplyr::mutate(variable = "age_years",
                test_source = "figure_1.R (code copied from AA_overview.R)")

stats_b <- dplyr::bind_rows(
  saved_tests |> dplyr::select(variable, group1, group2, n1, n2, statistic, p, p.adj, p.adj.signif, test_source),
  age_test |> dplyr::select(variable, group1, group2, n1, n2, statistic, p, p.adj, p.adj.signif, test_source)
) |>
  dplyr::mutate(test = "Wilcoxon rank-sum, Holm-adjusted")

# Bracket positions: stacked above the highest value of each variable.
# Only significant comparisons are shown, all with a single star (adjusted p < 0.05).
stats_b <- stats_b |>
  dplyr::left_join(num_df |>
                     dplyr::summarise(max_value = max(value),
                                      range_value = diff(range(value)),
                                      .by = variable),
                   by = "variable") |>
  dplyr::mutate(shown = p.adj.signif != "ns",
                star = dplyr::if_else(shown, "*", "")) |>
  dplyr::mutate(y.position = dplyr::if_else(
    shown,
    max_value + range_value * 0.1 * cumsum(shown),
    NA_real_), .by = variable)

save_panel(stats_b |> dplyr::select(-max_value, -range_value),
           "B", "metadata_statistical_tests",
           "islet_cartography_scrna/scripts/meta_data_overview/AA_overview.R; age test: islet_cartography_scrna/scripts/figures/figure_1.R")

#' Add significance brackets to a boxplot
#'
#' @param p boxplot from box_plot()
#' @param var variable name in stats_b
#'
#' @returns p with brackets
add_stars <- function(p, var) {
  df <- stats_b |> dplyr::filter(variable == var, shown)
  if (nrow(df) == 0) return(p)
  p +
    ggpubr::stat_pvalue_manual(df, label = "star",
                               xmin = "group1", xmax = "group2",
                               y.position = "y.position",
                               tip.length = 0.01, bracket.size = 0.3,
                               size = text_size, vjust = 0.5,
                               inherit.aes = FALSE)
}

p_age <- box_plot("age_years", "Age (years)") |> add_stars("age_years")
p_bmi <- box_plot("bmi", "BMI") |> add_stars("bmi")
p_hba <- box_plot("hba1c_percent", "HbA1c (%)") |> add_stars("hba1c_percent")

panel_b <- patchwork::wrap_plots(p_disease, p_sex, p_eth,
                                 p_age, p_bmi, p_hba,
                                 ncol = 3) &
  ggplot2::theme(legend.position = "none")

# Panel C: UMAP -----------------------------------------------------------
# Source: islet_cartography_scrna/scripts/annotate/AF_marker_genes_deseq2_cell_type_between_unique_donor.ipynb
# (UMAP made with scanpy, sc.pl.umap(adata, color = "cell_type")).
# UMAP coordinates and cell types are read directly from the h5ad file with rhdf5.
# In the h5ad file:
#   obsm/X_umap        UMAP coordinates (stored row-major, so R reads it as 2 x n_cells)
#   obs/_index         cell barcodes
#   obs/cell_type      categorical: 'codes' (0-based integers) + 'categories'
src_c <- "islet_cartography_scrna/scripts/annotate/AF_marker_genes_deseq2_cell_type_between_unique_donor.ipynb"
h5ad_path <- here::here("islet_cartography_scrna/data/anndata/AH_combined.h5ad")

umap <- rhdf5::h5read(h5ad_path, "obsm/X_umap")
barcodes <- rhdf5::h5read(h5ad_path, "obs/_index")
cell_type_codes <- rhdf5::h5read(h5ad_path, "obs/cell_type/codes")
cell_type_categories <- rhdf5::h5read(h5ad_path, "obs/cell_type/categories")
rhdf5::h5closeAll()

stopifnot(nrow(umap) == 2,
          ncol(umap) == length(barcodes),
          length(cell_type_codes) == length(barcodes),
          all(cell_type_codes >= 0))

umap_df <- tibble::tibble(
  barcode = as.character(barcodes),
  umap_1 = as.numeric(umap[1, ]),
  umap_2 = as.numeric(umap[2, ]),
  cell_type = as.character(cell_type_categories)[as.integer(cell_type_codes) + 1]
)

stopifnot(all(unique(umap_df$cell_type) %in% names(cell_type_colors)))

save_panel(umap_df, "C", "umap_cell_type", src_c)

# Label each cell type at the median of its UMAP coordinates
umap_labels <- umap_df |>
  dplyr::summarise(umap_1 = stats::median(umap_1),
                   umap_2 = stats::median(umap_2),
                   .by = cell_type) |>
  dplyr::mutate(label = stringr::str_to_sentence(gsub("_", " ", cell_type)))

panel_c <- umap_df |>
  dplyr::slice_sample(prop = 1) |>   # random plotting order, so no cell type is always on top
  ggplot2::ggplot(ggplot2::aes(x = umap_1, y = umap_2, colour = cell_type)) +
  ggrastr::geom_point_rast(size = 0.01, raster.dpi = 300, shape = 16) +
  ggrepel::geom_text_repel(data = umap_labels,
                           ggplot2::aes(label = label),
                           colour = "black", size = text_size,
                           family = "Arial", min.segment.length = 0) +
  ggplot2::scale_colour_manual(values = cell_type_colors) +
  ggplot2::labs(x = "UMAP 1", y = "UMAP 2") +
  ggplot2::coord_fixed() +
  fig_theme() +
  ggplot2::theme(legend.position = "none",
                 axis.text = ggplot2::element_blank(),
                 axis.ticks = ggplot2::element_blank())

# Panel D: top 4 marker genes ---------------------------------------------
## Cell type broad ----
# Source: islet_cartography_scrna/scripts/marker_genes/cell_type_broad_dotplot.R
# (top 4 markers from islet_cartography_scrna/scripts/marker_genes/cell_type_broad_robust_markers.R)
src_d_broad <- "islet_cartography_scrna/scripts/marker_genes/cell_type_broad_dotplot.R; islet_cartography_scrna/scripts/marker_genes/cell_type_broad_robust_markers.R"
broad_path <- here::here("islet_cartography_scrna/data/marker_genes/cell_type_broad")

top_4_broad <- vroom::vroom(paste0(broad_path, "/robust_markers/top_4.csv"), show_col_types = FALSE)

# robust markers are specific to one cell type, so every gene should only appear once
stopifnot(!any(duplicated(top_4_broad$gene_symbol)))

# Percentage of cells expressing each gene per cell type (0-100)
pct_expr_broad <- vroom::vroom(
  here::here("islet_cartography_scrna/data/annotate/deseq_onevsother_broad_unique/percentage_of_genes_expressed.csv"),
  show_col_types = FALSE) |>
  dplyr::filter(gene_symbol %in% top_4_broad$gene_symbol) |>
  tidyr::pivot_longer(-gene_symbol,
                      names_to = "cell_type_broad",
                      names_prefix = "pct_expr_cluster_",
                      values_to = "pct_expr")

# Pooled meta-analysis results (TE = pooled log2 fold change)
meta_broad <- base::list.files(path = paste0(broad_path, "/meta_pooled"),
                               pattern = "\\.csv$",
                               full.names = TRUE) |>
  purrr::set_names(~.x |> basename() |> stringr::str_remove("\\.csv$")) |>
  purrr::map(\(x) vroom::vroom(x, show_col_types = FALSE,
                               col_select = c(gene_symbol, TE))) |>
  purrr::list_rbind(names_to = "cell_type_broad") |>
  dplyr::filter(gene_symbol %in% top_4_broad$gene_symbol)

# Order cell types and genes so marker blocks run along the diagonal
cell_type_order <- top_4_broad |>
  dplyr::distinct(cell_type_broad) |>
  dplyr::pull(cell_type_broad)

gene_order <- top_4_broad |>
  dplyr::arrange(factor(cell_type_broad, levels = cell_type_order), rank) |>
  dplyr::pull(gene_symbol)

# All gene x cell type combinations
# TE is NA if the gene was not tested in that cell type (shown in grey)
dot_broad_df <- tidyr::expand_grid(gene_symbol = gene_order,
                                   cell_type_broad = cell_type_order) |>
  dplyr::left_join(pct_expr_broad, by = c("gene_symbol", "cell_type_broad")) |>
  dplyr::left_join(meta_broad, by = c("gene_symbol", "cell_type_broad")) |>
  dplyr::left_join(top_4_broad |> dplyr::select(gene_symbol, marker_of = cell_type_broad, rank),
                   by = "gene_symbol") |>
  dplyr::rename(pct_expressing = pct_expr, pooled_log2fc = TE)

save_panel(dot_broad_df, "D", "top_4_markers_cell_type_broad", src_d_broad)

p_dot_broad <- dot_broad_df |>
  dplyr::mutate(
    gene_symbol     = factor(gene_symbol, levels = gene_order),
    cell_type_broad = factor(cell_type_broad, levels = rev(cell_type_order)),
    marker_of       = factor(marker_of, levels = cell_type_order)
  ) |>
  ggplot2::ggplot(ggplot2::aes(x = gene_symbol, y = cell_type_broad)) +
  ggplot2::geom_point(ggplot2::aes(size = pct_expressing, colour = pooled_log2fc)) +
  ggplot2::facet_grid(~marker_of, scales = "free_x", space = "free_x",
                      labeller = ggplot2::as_labeller(\(x) stringr::str_to_sentence(gsub("_", " ", x)))) +
  ggplot2::scale_colour_gradientn(
    colors = vik(256),
    limits = c(-te_cap, te_cap),
    oob = scales::squish,
    na.value = "grey80",
    name = "Pooled\nlog2FC"
  ) +
  ggplot2::scale_size(range = c(0, 2.5), limits = c(0, 100),
                      breaks = c(25, 50, 75, 100),
                      name = "% cells\nexpressing") +
  ggplot2::scale_y_discrete(
    labels = function(y)(
      stringr::str_to_sentence(gsub("_", " ", y))
    )
  ) +
  ggplot2::labs(x = NULL, y = NULL) +
  fig_theme() +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic", size = 6),
                 axis.text.y = ggplot2::element_text(size = 7),
                 strip.text = ggplot2::element_text(size = 6, angle = 90, hjust = 0),
                 strip.clip = "off",
                 panel.spacing.x = ggplot2::unit(0.05, "cm"))

## Cell type between ----
# Source: islet_cartography_scrna/scripts/marker_genes/cell_type_between_dotplot.R
# (top 4 markers from islet_cartography_scrna/scripts/marker_genes/cell_type_between_robust_markers.R)
src_d_between <- "islet_cartography_scrna/scripts/marker_genes/cell_type_between_dotplot.R; islet_cartography_scrna/scripts/marker_genes/cell_type_between_robust_markers.R"
between_path <- here::here("islet_cartography_scrna/data/marker_genes/cell_type_between")

top_4_between <- vroom::vroom(paste0(between_path, "/robust_markers/top_4.csv"), show_col_types = FALSE)

# Pair order and cell type order within each pair (target first, as in top_4)
pair_cell_types <- top_4_between |>
  dplyr::distinct(pair, cell_type)

# Percentage of cells expressing each gene per cell type (0-100)
pct_expr_between <- vroom::vroom(
  here::here("islet_cartography_scrna/data/annotate/deseq_onevsother_unique_between/percentage_of_genes_expressed.csv"),
  show_col_types = FALSE) |>
  dplyr::filter(gene_symbol %in% top_4_between$gene_symbol) |>
  tidyr::pivot_longer(-gene_symbol,
                      names_to = "cell_type",
                      names_prefix = "pct_expr_cluster_",
                      values_to = "pct_expr")

# Pooled meta-analysis results (TE = pooled log2 fold change vs partner)
meta_between <- base::list.files(path = paste0(between_path, "/meta_pooled"),
                                 pattern = "\\.csv$",
                                 full.names = TRUE) |>
  purrr::set_names(~.x |> basename() |> stringr::str_remove("\\.csv$")) |>
  purrr::map(\(x) vroom::vroom(x, show_col_types = FALSE,
                               col_select = c(gene_symbol, TE))) |>
  purrr::list_rbind(names_to = "cell_type") |>
  dplyr::filter(gene_symbol %in% top_4_between$gene_symbol)

# All gene x cell type combinations within each pair
# TE is NA if the gene was not tested in that cell type (shown in grey)
dot_between_df <- top_4_between |>
  dplyr::select(pair, marker_of = cell_type, rank, gene_symbol) |>
  dplyr::left_join(pair_cell_types, by = "pair", relationship = "many-to-many") |>
  dplyr::left_join(pct_expr_between, by = c("gene_symbol", "cell_type")) |>
  dplyr::left_join(meta_between, by = c("gene_symbol", "cell_type")) |>
  dplyr::rename(pct_expressing = pct_expr, pooled_log2fc = TE)

save_panel(dot_between_df, "D", "top_4_markers_cell_type_between", src_d_between)

#' Dot plot for one pair of cell types
#'
#' @param df dot_between_df filtered to one pair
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
    ggplot2::geom_point(ggplot2::aes(size = pct_expressing, colour = pooled_log2fc)) +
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
    ggplot2::scale_size(range = c(0, 2.5), limits = c(0, 100),
                        breaks = c(25, 50, 75, 100),
                        name = "% cells\nexpressing") +
    ggplot2::scale_y_discrete(
      labels = function(y)(
        ggplot2::label_wrap_gen(width = 10)(stringr::str_to_sentence(gsub("_", " ", y)))
      )
    ) +
    fig_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic", size = 6),
                   axis.text.y = ggplot2::element_text(size = 6),
                   axis.title = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(size = 6),
                   panel.spacing.x = ggplot2::unit(0.05, "cm"))
}

p_dot_between <- dot_between_df |>
  split(~pair) |>
  purrr::map(pair_dotplot) |>
  patchwork::wrap_plots(ncol = 2)

panel_d <- (p_dot_broad | p_dot_between) +
  patchwork::plot_layout(guides = "collect", widths = c(2.4, 1)) &
  ggplot2::theme(legend.key.size = ggplot2::unit(0.2, "cm"),
                 legend.text = ggplot2::element_text(size = 5),
                 legend.title = ggplot2::element_text(size = 6),
                 legend.box.spacing = ggplot2::unit(0.1, "cm"))

# Panel E: forest plot and leave-one-out for one gene ---------------------
# Source: islet_cartography_scrna/scripts/marker_genes/cell_type_broad_forest.R
# Plot functions copied from meta_forest_plot() and loo_forest_plot() in
# islet_cartography_scrna/scripts/misc/marker_genes_functions.R
src_e <- "islet_cartography_scrna/scripts/marker_genes/cell_type_broad_forest.R; islet_cartography_scrna/scripts/misc/marker_genes_functions.R"

#' Load forest data for one gene
#'
#' @param path path to meta_forest or meta_forest_loo csv
#' @param gene gene symbol to keep
#' @param label_col column with the y-axis labels ("dataset" for meta, "omitted" for loo)
#'
#' @returns a dataframe
load_forest <- function(path, gene, label_col) {
  vroom::vroom(path, show_col_types = FALSE) |>
    dplyr::filter(gene_symbol == gene) |>
    # csv does not keep factor order, so restore it as in forest_plot_meta()/forest_plot_loo():
    # rows are saved sorted by TE with pooled last
    dplyr::arrange(row) |>
    dplyr::mutate("{label_col}" := forcats::fct_rev(forcats::fct_inorder(.data[[label_col]])))
}

forest_meta_df <- load_forest(
  path = paste0(broad_path, "/meta_forest/", forest_cell_type, ".csv"),
  gene = forest_gene,
  label_col = "dataset")

forest_loo_df <- load_forest(
  path = paste0(broad_path, "/meta_forest_loo/", forest_cell_type, ".csv"),
  gene = forest_gene,
  label_col = "omitted")

stopifnot(nrow(forest_meta_df) > 0, nrow(forest_loo_df) > 0)

save_panel(forest_meta_df, "E", glue::glue("forest_{forest_gene}_{forest_cell_type}"), src_e)
save_panel(forest_loo_df, "E", glue::glue("leave_one_out_{forest_gene}_{forest_cell_type}"), src_e)

# Copied from meta_forest_plot().
# Changed: only the forest plot is kept (no table); square panel;
# no caption;
# title set on the plot, so the panel can be nested in the figure.
meta_forest_plot <- function(meta_df, title, x_axis){
  meta_df |> 
    ggplot2::ggplot(ggplot2::aes(x = TE, y = dataset, shape = type, color = type)) +
    ggplot2::geom_vline(xintercept = 0, color = "grey") +
    ggplot2::geom_pointrange(ggplot2::aes(xmin = lower, xmax = upper), size = 0.15) +
    ggplot2::scale_x_continuous(
      breaks = scales::pretty_breaks(n = 4),
      labels = scales::label_number(accuracy = 1)
    ) +
    ggplot2::scale_shape_manual(values = c(dataset = 16, pooled = 18)) +
    ggplot2::scale_color_manual(values = c(dataset = "black", pooled = "red")) +
    ggplot2::scale_y_discrete(labels = function(x) stringr::str_to_upper(x) |> 
                                stringr::str_replace("_", " ")) +
    ggplot2::labs(x = x_axis, title = title) +
    fig_theme() +
    ggplot2::theme(axis.title.y = ggplot2::element_blank(),
                   axis.text.y = ggplot2::element_text(size = 6),
                   legend.position = "none",
                   aspect.ratio = 1)
}

# Copied from loo_forest_plot().
# Changed: only the forest plot is kept (no table, no caption); square panel;
# title set on the plot, so the panel can be nested in the figure.
loo_forest_plot <- function(loo_df, title, x_axis) {
  loo_df |>
    ggplot2::ggplot(ggplot2::aes(x = TE, y = omitted, shape = type, color = type)) +
    ggplot2::geom_vline(xintercept = 0, color = "grey") +
    ggplot2::geom_pointrange(ggplot2::aes(xmin = lower, xmax = upper), size = 0.15) +
    ggplot2::scale_x_continuous(
      breaks = scales::pretty_breaks(n = 4),
      labels = scales::label_number(accuracy = 1)
    ) +
    ggplot2::scale_shape_manual(values = c(dataset = 16, pooled = 18)) +
    ggplot2::scale_color_manual(values = c(dataset = "black", pooled = "red")) +
    ggplot2::scale_y_discrete(labels = function(x) stringr::str_to_upper(x) |>
                                stringr::str_replace("_", " ")) +
    ggplot2::labs(x = x_axis, y = "Omitted dataset", title = title) +
    fig_theme() +
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = 6),
                   legend.position = "none",
                   aspect.ratio = 1)
}

panel_e <- patchwork::wrap_plots(
  patchwork::wrap_elements(full = meta_forest_plot(
    meta_df = forest_meta_df,
    title = "Meta-analysis",
    x_axis = "Log2 fold change")),
  patchwork::wrap_elements(full = loo_forest_plot(
    loo_df = forest_loo_df,
    title = "Leave-one-out",
    x_axis = "Log2 fold change")),
  nrow = 1,
  widths = c(1, 1))

# Panel F: cell type proportions ------------------------------------------
# Source: islet_cartography_scrna/scripts/cell_type_proportions/cell_type_proportions.R
# Needs meta_analysis_nd_t2d.csv, written by the source script.
src_f <- "islet_cartography_scrna/scripts/cell_type_proportions/cell_type_proportions.R"

prop_path <- here::here("islet_cartography_scrna/data/cell_type_proportions/files/meta_analysis_nd_t2d.csv")
if (!file.exists(prop_path)) {
  stop("Missing ", prop_path, ". Run cell_type_proportions.R first.")
}

meta_plot <- vroom::vroom(prop_path, show_col_types = FALSE)

expected_cols <- c("cell_type_broad", "n_datasets", "TE", "seTE", "lower", "upper",
                   "pval", "tau2", "I2", "k", "fdr", "star")
stopifnot(all(expected_cols %in% colnames(meta_plot)))

# star is "" in the source; written to csv it is read back as NA
meta_plot <- meta_plot |>
  dplyr::mutate(star = dplyr::if_else(fdr <= 0.05, "*", ""))

save_panel(meta_plot |>
             dplyr::rename(log_odds_ratio = TE, se_log_odds_ratio = seTE,
                           ci_lower = lower, ci_upper = upper),
           "F", "cell_type_proportions_t2d_vs_nd", src_f)

# order of cells
cell_order <- meta_plot |> dplyr::arrange(TE) |>
  dplyr::pull(cell_type_broad)

meta_plot$cell_type_broad <- factor(meta_plot$cell_type_broad, levels = cell_order)

overview <- meta_plot |>
  ggplot2::ggplot(ggplot2::aes(x = TE, y = cell_type_broad)) +
  ggplot2::geom_pointrange(ggplot2::aes(xmin = lower, xmax = upper), size = 0.15) +
  ggplot2::geom_text(ggplot2::aes(label = star, x = upper + 0.1),
                     vjust = 0.8, color = "black", size = 10 / ggplot2::.pt) +
  ggplot2::scale_x_continuous(
    breaks = scales::pretty_breaks(n = 6),
    labels = scales::label_number(accuracy = 0.1)
  ) +
  ggplot2::scale_y_discrete(labels = function(x) stringr::str_to_sentence(x) |>
                              stringr::str_replace("_", " ")) +
  ggplot2::labs(title = "The odds of being a cell type in T2D",
                x = "Log odds ratio") +
  ggplot2::geom_vline(xintercept = 0) +
  fig_theme() +
  ggplot2::theme(axis.title.y = ggplot2::element_blank(),
                 aspect.ratio = 1)

max_n <- max(meta_plot$n_datasets)
n_dataset <- meta_plot |>
  ggplot2::ggplot(ggplot2::aes(x = n_datasets, y = cell_type_broad)) +
  ggplot2::geom_bar(stat = "identity", position = ggplot2::position_dodge()) +
  ggplot2::labs(x = "Number of datasets") +
  ggplot2::scale_x_continuous(
    breaks = c(0, max_n),
    labels = scales::label_number(accuracy = 1),
    expand = ggplot2::expansion(mult = c(0, 0.05))
  ) +
  fig_theme() +
  ggplot2::theme(axis.text.y = ggplot2::element_blank(),
                 axis.ticks.y = ggplot2::element_blank(),
                 axis.title.y = ggplot2::element_blank(),
                 aspect.ratio = 1 / 0.3)

panel_f <- overview + n_dataset + patchwork::plot_layout(widths = c(1, 0.3))

# Combine panels ----------------------------------------------------------
# Nested patchworks are wrapped so each panel gets one tag
# Row 1: A
# Row 2: B | C
# Row 3: D
# Row 4: E | F. The row is kept low so the square plots are limited by the row height,
# which makes the two forest plots in E and the proportion plot in F the same size.
row_1 <- patchwork::wrap_elements(plot = panel_a) |> panel_title("A", "Atlas summary")
row_2 <- (patchwork::wrap_elements(plot = panel_b) |> panel_title("B", "Donor characteristics")) +
  panel_title(panel_c, "C", "UMAP") +
  patchwork::plot_layout(widths = c(1.5, 1))
row_3 <- patchwork::wrap_elements(plot = panel_d) |> panel_title("D", "Robust marker genes")
row_4 <- (patchwork::wrap_elements(plot = panel_e) |>
            panel_title("E", glue::glue("{forest_gene} in {forest_cell_type} cells vs other cell types"))) +
  (patchwork::wrap_elements(plot = panel_f) |> panel_title("F", "Cell type proportions")) +
  patchwork::plot_layout(widths = c(1.7, 1))

figure_1 <- (row_1 / row_2 / row_3 / row_4) +
  patchwork::plot_layout(heights = c(0.6, 1.1, 0.95, 0.65))

# Save --------------------------------------------------------------------
grDevices::cairo_pdf(file.path(out_path, "figure_1.pdf"),
                     width = 8.27,
                     height = 11.69,
                     family = "Arial")
print(figure_1)
dev.off()

manifest |>
  purrr::list_rbind() |>
  vroom::vroom_write(file.path(out_path, "figure_1_manifest.csv"), delim = ",")

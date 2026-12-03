# Description -------------------------------------------------------------
# Correlation of datasets
# Setup -------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
set.seed(1000)
vik <- khroma::color("vik")

base_path <- here::here("islet_cartography_scrna/data/differential_genes_across_disease/nd_t2d_per_dataset")

# load --------------------------------------------------------------------
meta_res <- list.files(paste0(base_path, "meta_forest/"), pattern = "\\.csv$", full.names = TRUE) |> 
  purrr::set_names(\(x) stringr::str_remove(basename(x), "\\.csv$")) |> 
  purrr::map(\(path) path |> 
               vroom::vroom() |> 
               dplyr::filter(dataset == "Random", !is.na(pval)) |> 
               dplyr::mutate(fdr = stats::p.adjust(pval, method = "fdr"),
                             sig = dplyr::if_else(fdr <= 0.05, "TRUE", "FALSE")))


# number of sig genes -----------------------------------------------------
all_files <- list.files(base_path, pattern = "\\.csv$", full.names = TRUE)
df_paths <- all_files |>
  purrr::discard(\(x) stringr::str_detect(
    basename(x),
    "_sample_meta\\.csv$|^mean_genes_expressed|^percentage_of_genes_expressed"
  )) |>
  purrr::set_names(\(x) stringr::str_remove(basename(x), "\\.csv$"))


deg_res <- df_paths |> 
  purrr::map(\(path) path |> 
               vroom::vroom() |> 
               dplyr::filter(!is.na(padj)) |> 
               dplyr::group_by(dataset) |> 
               dplyr::mutate(sig = dplyr::if_else(padj <= 0.05, "TRUE", "FALSE")) |> 
               dplyr::ungroup()) |> 
  purrr::list_rbind(names_to = "cell_type")

pdf(paste0(base_path, "/plots/n_sig_genes_per_dataset.pdf"), width =12, height = 2)
deg_res |> 
  dplyr::count(cell_type, dataset, sig) |> 
  tidyr::complete(tidyr::nesting(cell_type, dataset),
                  tidyr::nesting(sig)) |> 
  dplyr::filter(sig == "TRUE") |> 
  dplyr::mutate(n = dplyr::if_else(is.na(n), 0, n)) |> 
  ggplot2::ggplot(ggplot2::aes(x = dataset, y = n)) +
  ggplot2::geom_bar(stat = "identity", position = ggplot2::position_dodge()) +
  ggplot2::facet_wrap(~cell_type, scales = "free", nrow = 1, space = "free_x") +
  my_theme()
dev.off()


# plots per cell and dataset ----------------------------------------------
# Deseq2 uses an independet filter to filter gene with low counts before p-value correction
cutoffs <- deg_res |>
  dplyr::filter(!is.na(padj)) |>
  dplyr::summarise(min_baseMean_kept = min(baseMean),
                   n_tested = dplyr::n(),
                   .by = c(cell_type, dataset))

deg_res_nest <- deg_res |>
  dplyr::inner_join(cutoffs, by = c("cell_type", "dataset")) |>
  dplyr::filter(baseMean >= min_baseMean_kept) |>
  tidyr::nest(.by = c(cell_type, dataset))

# p-value plot ------------------------------------------------------------
pdf(paste0(base_path, "/plots/pvalue_histogram_per_dataset.pdf"), width =2, height = 2)
deg_res_nest |> 
  dplyr::mutate(plot = purrr::pmap(list(data, cell_type, dataset), \(df, ct, ds)   
                df |> 
                  ggplot2::ggplot(ggplot2::aes(x=pvalue)) +
                  ggplot2::geom_histogram(fill = cell_type_colors[[ct]]) +
                  ggplot2::labs(title = snakecase::to_title_case(ct), 
                                subtitle = stringr::str_to_upper(ds) |> 
                                  stringr::str_replace("_", " ")) +
                  my_theme())) |> 
  dplyr::pull(plot) |> 
  purrr::iwalk(print)
dev.off()

# p-value split by basemean -----------------------------------------------
# Are high-expression genes are conservative, this can mean that deseq used the mean-dispersion fallback.
pdf(paste0(base_path, "/plots/pvalue_histogram_per_dataset_basemean_groups.pdf"), width =4, height = 2)
deg_res_nest |> 
  dplyr::mutate(plot = purrr::pmap(list(data, cell_type, dataset), \(df, ct, ds)   
                                   df |> 
                                     dplyr::mutate(expr = dplyr::ntile(baseMean, 3) |>
                                                     factor(labels = c("Low", "Mid", "High"))) |>
                                     ggplot2::ggplot(ggplot2::aes(x=pvalue)) +
                                     ggplot2::geom_histogram(fill = cell_type_colors[[ct]]) +
                                     ggplot2::facet_wrap(~expr, nrow = 1) +
                                     ggplot2::labs(title = snakecase::to_title_case(ct), 
                                                   subtitle = stringr::str_to_upper(ds) |> 
                                                     stringr::str_replace("_", " ")) +
                                     my_theme())) |> 
  dplyr::pull(plot) |> 
  purrr::iwalk(print)
dev.off()


# Dispersion trend --------------------------------------------------------
# genevise vs fitted vs final
# If the fitted line is perfectly flat, PyDESeq2 used the mean-based fallback.
pdf(paste0(base_path, "/plots/dispersion_trends.pdf"), width =2, height = 2)
deg_res_nest |> 
  dplyr::mutate(plot = purrr::pmap(list(data, cell_type, dataset), \(df, ct, ds)   
                                   df |>  
                                     dplyr::filter(baseMean > 0, !is.na(genewise_dispersions)) |>
                                     ggplot2::ggplot(ggplot2::aes(x = baseMean)) +
                                     ggrastr::geom_point_rast(ggplot2::aes(y = genewise_dispersions),
                                                         colour = "grey60", size = 0.2, alpha = 0.4) +
                                     ggrastr::geom_point_rast(ggplot2::aes(y = dispersions),
                                                         colour = cell_type_colors[[ct]], size = 0.2, alpha = 0.4) +
                                     ggplot2::geom_line(ggplot2::aes(y = fitted_dispersions), colour = "black") +
                                     ggplot2::scale_x_log10() + ggplot2::scale_y_log10() +
                                     ggplot2::labs(x = "Mean of normalized counts", y = "Dispersion") +
                                     ggplot2::labs(title = snakecase::to_title_case(ct), 
                                                   subtitle = stringr::str_to_upper(ds) |> 
                                                     stringr::str_replace("_", " ")) +
                                     my_theme())) |> 
  dplyr::pull(plot) |> 
  purrr::iwalk(print)
dev.off()

# Wald statistic ----------------------------------------------------------
# Under the null, most genes should have stat that is N(0,1) (Normally distributed). 
# A narrower central body means the test is conservative. 
pdf(paste0(base_path, "/plots/wald_statistic.pdf"), width = 2, height = 2)
deg_res_nest |> 
  dplyr::mutate(plot = purrr::pmap(list(data, cell_type, dataset), \(df, ct, ds) {
    df <- df |> dplyr::filter(!is.na(stat))
    s <- stats::mad(df$stat)  # mean absolute deviation
    
    df |> 
      ggplot2::ggplot(ggplot2::aes(x = stat)) +
      ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)),
                              fill = cell_type_colors[[ct]], bins = 60) +
      ggplot2::stat_function(fun = dnorm, colour = "black") +
      ggplot2::stat_function(fun = dnorm, args = list(sd = s),
                             colour = "black", linetype = "dashed") +
      ggplot2::coord_cartesian(xlim = c(-6, 6)) +
      ggplot2::labs(x = "Wald stat",
                    title = snakecase::to_title_case(ct), 
                    subtitle = stringr::str_to_upper(ds) |> 
                      stringr::str_replace("_", " "),
                    caption = paste0("MAD = ", round(s, 2))) +
      my_theme()
  })) |> 
  dplyr::pull(plot) |> 
  purrr::iwalk(print)
dev.off()

deg_res |>
  dplyr::filter(!is.na(padj)) |>
  dplyr::summarise(min_baseMean_kept = min(baseMean),
                   n_tested = dplyr::n(),
                   .by = c(cell_type, dataset))

# logfc correlation -------------------------------------------------------
logfc <- list.files(paste0(base_path, "/meta_forest/"), pattern = "\\.csv$", full.names = TRUE) |> 
  purrr::set_names(\(x) stringr::str_remove(basename(x), "\\.csv$")) |> 
  purrr::map(\(path) path |> 
               vroom::vroom() |> 
               dplyr::filter(!dataset == "Random") |> 
               dplyr::mutate(fdr = stats::p.adjust(pval, method = "fdr"),
                             sig = dplyr::if_else(fdr <= 0.05, "TRUE", "FALSE")))

pdf(paste0(base_path, "/plots/logfc_correlation.pdf"), width =2, height = 2)
logfc |> 
  purrr::imap(\(df, ct) df |> 
                dplyr::select(gene_symbol, dataset, TE) |> 
                tidyr::pivot_wider(names_from = dataset, values_from = TE) |> 
                tibble::column_to_rownames("gene_symbol") |> 
                tidyr::drop_na() |> 
                cor() |> 
                ggcorrplot::ggcorrplot(hc.order = T, 
                                       outline.color = "grey", 
                                       lab = T, lab_size = 1) +
                ggplot2::labs(title = snakecase::to_title_case(ct)) +
                my_theme())
dev.off()

# Volcano plot ------------------------------------------------------------
meta_logfc <- list.files(paste0(base_path, "/meta_forest/"), pattern = "\\.csv$", full.names = TRUE) |> 
  purrr::set_names(\(x) stringr::str_remove(basename(x), "\\.csv$")) |> 
  purrr::map(\(path) path |> 
               vroom::vroom() |> 
               dplyr::filter(dataset == "Random") |> 
               dplyr::mutate(fdr = stats::p.adjust(pval, method = "fdr"),
                             sig = dplyr::if_else(fdr <= 0.05, "TRUE", "FALSE")))


pdf(paste0(base_path, "/plots/meta_pooled_volcano_plot.pdf"), width =2, height = 2)
meta_logfc |> 
  purrr::imap(\(df, ct) df |> 
          ggplot2::ggplot(ggplot2::aes(x = TE, y = -log10(fdr))) +
          ggrastr::geom_point_rast(size = 0.1, color = cell_type_colors[[ct]]) +
          ggplot2::geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
          ggplot2::geom_vline(xintercept = 0, colour = "grey60") +
          ggplot2::labs(x = expression(log[2](FoldChange)), 
                        y = expression(-log[10](FDR))) +
          ggplot2::scale_color_manual(values = cell_type_colors))
dev.off()


# Forest plot -------------------------------------------------------------
meta_beta <- list.files(paste0(base_path, "/meta_forest/"), pattern = "\\.csv$", full.names = TRUE) |> 
  purrr::set_names(\(x) stringr::str_remove(basename(x), "\\.csv$")) |> 
  purrr::map(\(path) path |> 
               vroom::vroom()) |> 
  purrr::pluck("beta")

meta_beta |> 
  dplyr::filter(gene_symbol == "LINC01503") |> 
  meta_forest_plot("beta", "log2fc")


# Prepare labels
meta_df <- meta_beta |>
  dplyr::mutate(
    est_ci = sprintf("%.2f [%.2f, %.2f]", TE, lower, upper),
    se_lab = sprintf("%.2f", se),
    w_lab  = sprintf("%.1f%%", weight),
    n_e    = n.e,
    n_c    = n.c
  ) |> 
  dplyr::filter(gene_symbol == "LINC01503")

# Make table
tab_long <- meta_df |>
  dplyr::select(dataset, type, `log OR [95% CI]` = est_ci, SE = se_lab, `n (Exp)` = n_e, `n (Ctrl)` = n_c,
                Weight = w_lab) |>
  dplyr::mutate(dplyr::across(-c(dataset, type), as.character)) |>
  tidyr::pivot_longer(-c(dataset, type), names_to = "col", values_to = "label") |>
  dplyr::mutate(col = factor(col, levels = c("log OR [95% CI]", "SE", "n (Exp)", "n (Ctrl)", "Weight")))

tab_p <- tab_long |>
  ggplot2::ggplot(ggplot2::aes(x = col, y = dataset, label = label,
                               fontface = ifelse(type == "pooled", "bold", "plain"))) +
  ggplot2::geom_text(size = 2, hjust = 0.5) +
  ggplot2::scale_x_discrete(position = "top") +
  my_theme_void() +
  ggplot2::theme(axis.text.x = ggplot2::element_text(face = "bold", size = 5))

# Make forest plot
pooled <- meta_df |> dplyr::filter(type == "pooled")

het_label <- sprintf("Heterogenity: I\u00B2 = %.1f%% p = %.3f", pooled$I2 * 100, pooled$pval)

forest_p <- meta_df |> 
  ggplot2::ggplot(ggplot2::aes(x = TE, y =dataset, shape = type, color = type)) +
  ggplot2::geom_vline(xintercept = 0, color = "grey") +
  ggplot2::geom_pointrange(ggplot2::aes(xmin = lower, xmax = upper), size = 0.3) +
  ggplot2::scale_x_continuous(
    breaks = scales::pretty_breaks(n = 6),
    labels = scales::label_number(accuracy = 0.1)
  ) +
  ggplot2::scale_shape_manual(values = c(dataset = 16, pooled = 18)) +
  ggplot2::scale_color_manual(values = c(dataset = "black", pooled = "red")) +
  ggplot2::scale_y_discrete(labels = function(x) stringr::str_to_upper(x) |> 
                              stringr::str_replace("_", " ")) +
  ggplot2::labs(x = x_axis,
                caption = het_label) +
  my_theme() +
  ggplot2::theme(axis.title.y = ggplot2::element_blank(),
                 legend.position = "none")

return(forest_p + tab_p + patchwork::plot_layout(widths = c(0.5, 2)) + 
         plot_annotation(title = title, 
                         theme=ggplot2::theme(plot.title=ggplot2::element_text(hjust=0.5))))

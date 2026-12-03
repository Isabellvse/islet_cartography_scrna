# Meta analysis of DEGs ---------------------------------------------------
#' Load DESeq2 results as a dataframe with columns needed for metagen
#'
#' @param deseq_path path to DESeq2 results
#' @param meta_path path to sample meta data (only used for "markers")
#' @param target target cell type, e.g. "beta" (only used for "markers")
#' @param analysis one of "markers", "t2d_nd", "pre_nd"
#'
#' @returns a dataframe with TE, seTE, padj, dataset, ne, nc, ...
load_deseq2_results <- function(deseq_path, meta_path = NULL, target = NULL,
                                analysis = c("markers", "t2d_nd", "pre_nd")) {
  analysis <- match.arg(analysis)
  
  cols <- c("gene_symbol", "log2FoldChange", "lfcSE", "padj",
            "target", "reference", "dataset", "t2d", "nd", "pre")
  
  res <- vroom::vroom(deseq_path, show_col_types = FALSE,
                      col_select = dplyr::any_of(cols)) |>
    dplyr::rename(TE = log2FoldChange, seTE = lfcSE)
  
  if (analysis == "markers") {
    stopifnot(!is.null(meta_path), !is.null(target))
    
    meta <- vroom::vroom(meta_path, show_col_types = FALSE)
    # Get grouping columns
    grp_col <- names(meta)[startsWith(names(meta), paste0(target, "_vs_"))]
    
    counts <- meta |>
      dplyr::rename(group = dplyr::all_of(grp_col)) |>
      dplyr::count(dataset, group) |>
      tidyr::pivot_wider(names_from = group, values_from = n)
    
    other <- setdiff(names(counts), c("dataset", target))
    counts <- dplyr::rename(counts, ne = dplyr::all_of(target), nc = dplyr::all_of(other))
    
    
    res <- dplyr::left_join(res, counts, by = "dataset")
    
  } else {
    exp_col <- c(t2d_nd = "t2d", pre_nd = "pre")[[analysis]]
    res <- dplyr::rename(res, ne = dplyr::all_of(exp_col), nc = nd)
  }
  
  res
}

#' Return data for forest plot, meta analysis
#'
#' @param m metagen object
#'
#' @returns a dataframe
forest_plot_meta <- function(m){
  studies <- tibble(
    dataset = m$studlab,
    TE = m$TE,
    se = m$seTE,
    lower = m$lower,
    upper = m$upper,
    n.e = m$n.e,
    n.c = m$n.c,
    weight = 100 * m$w.random / sum(m$w.random),
    type = "dataset")
  
  pooled <- tibble(
    dataset = "Random",
    TE = m$TE.random,
    se = m$seTE.random,
    lower = m$lower.random,
    upper = m$upper.random,
    n.e = sum(m$n.e),
    n.c = sum(m$n.c),
    weight = 100,
    type = "pooled",
    I2 = m$I2,
    tau2 = m$tau2,
    pval = m$pval.random
  )
  
  dat <- studies |>
    dplyr::arrange(TE) |>
    dplyr::bind_rows(pooled) |>
    dplyr::mutate(
      dataset = forcats::fct_rev(forcats::fct_inorder(dataset))   # keep current order, pooled at bottom
    )
  
  return(dat)
}

#' Return data for forest plot, leave-one-out analysis
#'
#' @param m metainf object (from loo)
#'
#' @returns a dataframe 
forest_plot_loo <- function(m){
  loo <- tibble(
    omitted = sub("^Omitting ", "", m$studlab),
    TE = m$TE,
    se = m$seTE,
    lower = m$lower,
    upper = m$upper,
    pval = m$pval,
    tau2 = m$tau2,
    I2 = m$I2,
    type = "dataset")
  
  pooled <- 
    tibble(omitted = "None (all datasets)",
           TE = m$TE.pooled, se = m$seTE.pooled,
           lower = m$lower.pooled, upper = m$upper.pooled,
           pval = m$pval.pooled, tau2 = m$tau2.pooled, I2 = m$I2.pooled, 
           type    = "pooled")
  
  dat <- loo |>
    dplyr::arrange(TE) |>
    dplyr::bind_rows(pooled) |>
    dplyr::mutate(
      omitted = forcats::fct_rev(forcats::fct_inorder(omitted))   # keep current order, pooled at bottom
    )
  
  return(dat)
}

#' Count how many dataset-level TEs share the direction of the pooled TE
#'
#' @param m metagen object
#' @returns a one-row tibble
direction_agreement <- function(m) {
  ok <- !is.na(m$TE)
  n_agree  <- sum(sign(m$TE[ok]) == sign(m$TE.random))
  n_total  <- sum(ok)
  
  tibble::tibble(
    n_datasets  = n_total,
    n_agree_dir = n_agree,
    prop_agree  = n_agree / n_total
  )
}

#' Everything for one gene (runs on a worker): returns only small tables
# process_gene <- function(df) {
#   m   <- meta::metagen(
#     TE = TE, seTE = seTE, studlab = dataset, data = df, n.e = ne, n.c = nc,
#     method.tau = "DL", prediction = FALSE, common = FALSE, random = TRUE)
#   loo <- meta::metainf(m, pooled = "random")
#   
#   tibble::tibble(
#     pooled_data = list(dplyr::bind_cols(meta::metabind(list(m))$data,
#                                         direction_agreement(m))),
#     forest_meta = list(forest_plot_meta(m)),
#     forest_loo  = list(forest_plot_loo(loo))
#   )
# }



process_gene <- function(df) {
  msgs <- character()
  
  res <- withCallingHandlers(
    {
      m   <- meta::metagen(
        TE = TE, seTE = seTE, studlab = dataset, data = df, n.e = ne, n.c = nc,
        method.tau = "DL", prediction = FALSE, common = FALSE, random = TRUE)
      loo <- meta::metainf(m, pooled = "random")
      
      list(
        pooled = dplyr::bind_cols(meta::metabind(list(m))$data,
                                  direction_agreement(m)),
        forest_meta = forest_plot_meta(m),
        forest_loo  = forest_plot_loo(loo)
      )
    },
    warning = \(w) {
      msgs <<- c(msgs, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  
  # Warnings go into the pooled table
  res$pooled$warned   <- length(msgs) > 0
  res$pooled$warn_msg <- if (length(msgs) > 0) {
    paste(unique(msgs), collapse = " | ")
  } else {
    NA_character_
  }
  
  tibble::tibble(
    pooled_data = list(res$pooled),
    forest_meta = list(res$forest_meta),
    forest_loo  = list(res$forest_loo)
  )
}



#' meta analysis and loo for one gene
#'
#' @param deseq_path path to deseq results
#' @param meta_path path to meta data
#' @param target target cell type e.g. "beta"
#'
#' @returns a nested data frame
run_metagen_deseq2 <- function(deseq_path, meta_path, target, analysis) {
  load_deseq2_results(deseq_path, meta_path, target = target, analysis = analysis) |>
    tidyr::nest(.by = "gene_symbol") |>
    dplyr::filter(purrr::map_int(data, nrow) > 1) |>
    dplyr::mutate(
      res = furrr::future_map(
        data, process_gene,
        .options = furrr::furrr_options(scheduling = 4, seed = NULL))
    ) |>
    dplyr::select(-data) |>
    tidyr::unnest(res)  
}

#' unnest data for each gene
#'
#' @param output name of output file name
#' @param col columns to get data from
#'
#' @returns a dataframe
unnest_gene <- function(output, col) {
  output |>
    dplyr::select(gene_symbol, dplyr::all_of(col)) |>
    tidyr::unnest(dplyr::all_of(col)) |>
    dplyr::mutate(row = dplyr::row_number(), .by = gene_symbol, .after = gene_symbol) |>
    dplyr::mutate(dplyr::across(where(is.factor), as.character))
}

#' run and save meta analysis for genes
#'
#' @param deseq_path path to deseq2 results
#' @param target target cell type e.g. 'beta'
#' @param meta_path path to meta data
#' @param save_path base path to save outputs
#' @param overwrite whether to overwrite results
#'
#' @returns nothing
# process_and_save <- function(deseq_path, target, analysis = "markers", meta_path, save_path, overwrite = FALSE) {
#   out <- \(sub, ext) file.path(save_path, sub, paste0(target, ".", ext))
#   
#   if (!overwrite && file.exists(out("meta_forest_loo", "csv"))) {
#     message("Already exists - skipping ", target)
#     return(invisible(NULL))
#   }
#   
#   message("Processing: ", target)
#   
#   output <- run_metagen_deseq2(deseq_path, meta_path, target, analysis)
#   
#   purrr::walk2(
#     c("pooled_data", "forest_meta", "forest_loo"),
#     c("meta_pooled", "meta_forest", "meta_forest_loo"),
#     \(col, sub) vroom::vroom_write(unnest_gene(output, col), out(sub, "csv"), delim = ",")
#   )
#   
#   invisible(NULL)
# }


process_and_save <- function(deseq_path, target, analysis = "markers", meta_path, save_path, overwrite = FALSE) {
  out <- \(sub, ext) file.path(save_path, sub, paste0(target, ".", ext))
  
  if (!overwrite && file.exists(out("meta_forest_loo", "csv"))) {
    message("Already exists - skipping ", target)
    return(invisible(NULL))
  }
  
  message("Processing: ", target)
  
  output <- run_metagen_deseq2(deseq_path, meta_path, target, analysis)
  
  # Quick summary in the console
  n_warned <- sum(purrr::map_lgl(output$pooled_data, \(x) isTRUE(x$warned)))
  message(target, ": ", n_warned, " of ", nrow(output), " genes had warnings")
  
  purrr::walk2(
    c("pooled_data", "forest_meta", "forest_loo"),
    c("meta_pooled", "meta_forest", "meta_forest_loo"),
    \(col, sub) vroom::vroom_write(unnest_gene(output, col), out(sub, "csv"), delim = ",")
  )
  
  invisible(NULL)
}


# Plotting ----------------------------------------------------------------
#' Make a forest plot of meta data
#'
#' @param meta_df A dataframe with relevant meta data information
#' @param title A character string, with title of plot
#' @param x_axis A character string with x-axis title
#'
#' @returns Patchwork object
meta_forest_plot <- function(meta_df, title, x_axis){
  
  # Prepare labels
  meta_df <- meta_df |>
    dplyr::mutate(
      est_ci = sprintf("%.2f [%.2f, %.2f]", TE, lower, upper),
      se_lab = sprintf("%.2f", se),
      w_lab  = sprintf("%.1f%%", weight),
      n_e    = n.e,
      n_c    = n.c
    )
  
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
  
}

#' Make a forest plot of leave-one-out meta analysis
#'
#' @param loo_df A dataframe with relevant loo data information
#' @param title A character string, with title of plot
#' @param x_axis A character string with x-axis title
#'
#' @returns Patchwork object
loo_forest_plot <- function(loo_df, title, x_axis) {
  
  # Prepare labels; keep numeric I2/pval for the caption
  loo_df <- loo_df |>
    dplyr::mutate(
      est_ci  = sprintf("%.2f [%.2f, %.2f]", TE, lower, upper),
      se_lab  = sprintf("%.2f", se),
      tau2_lab = sprintf("%.3f", tau2),
      I2_lab  = sprintf("%.1f%%", I2 * 100),
      p_lab   = sprintf("%.2f", pval)
    )
  
  # Make table
  tab_long <- loo_df |>
    dplyr::select(omitted, type,
                  SE = se_lab,
                  `log OR [95% CI]` = est_ci,
                  p = p_lab,
                  tau2 = tau2_lab,
                  I2 = I2_lab) |>
    tidyr::pivot_longer(-c(omitted, type), names_to = "col", values_to = "label") |>
    dplyr::mutate(col = factor(col,
                               levels = c("log OR [95% CI]", "SE", "p", "tau2", "I2"),
                               labels = c("log OR [95% CI]", "SE", "p", "tau\u00B2", "I\u00B2")))
  
  tab_p <- tab_long |>
    ggplot2::ggplot(ggplot2::aes(x = col, y = omitted, label = label,
                                 fontface = ifelse(type == "pooled", "bold", "plain"))) +
    ggplot2::geom_text(size = 2, hjust = 0.5) +
    ggplot2::scale_x_discrete(position = "top") +
    my_theme_void() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(face = "bold", size = 5))
  
  # Make forest plot
  pooled <- loo_df |> dplyr::filter(type == "pooled")
  het_label <- sprintf("Heterogeneity (all datasets): I\u00B2 = %.1f%%, tau\u00B2 = %.3f, p = %.3f",
                       pooled$I2 * 100, pooled$tau2, pooled$pval)
  
  forest_p <- loo_df |>
    ggplot2::ggplot(ggplot2::aes(x = TE, y = omitted, shape = type, color = type)) +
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
    ggplot2::labs(x = x_axis, y = "Omitted dataset", caption = het_label) +
    my_theme() +
    ggplot2::theme(legend.position = "none")
  
  forest_p + tab_p +
    patchwork::plot_layout(widths = c(0.5, 2)) +
    patchwork::plot_annotation(
      title = title,
      theme = ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5))
    )
}


# Evidence score ----------------------------------------------------------
directional_evidence_score <- function(raw_path, meta_path, save_path, name, overwrite = FALSE){
  out_file <- file.path(save_path, paste0(name, ".csv"))
  todo <- overwrite | !file.exists(out_file)
  
  if(!any(todo)) {
    message("The score file already exist - skipping")
    return(invisible(NULL))
  }
  
  # Raw deg data, not found in more than 1 dataset
  df <- raw_path |> 
    vroom::vroom() |> 
    tidyr::nest(.by = 'gene_symbol') |> 
    dplyr::filter(purrr::map_int(data, ~sum(!is.na(.x$log2FoldChange))) > 1) |> 
    tidyr::unnest("data") |> 
    tidyr::drop_na(log2FoldChange, lfcSE) 
  
  # Generate vote count
  votecount <- df |> 
    dplyr::group_by(gene_symbol) |>
    dplyr::summarise(
      k = dplyr::n(),
      k_pos = sum(log2FoldChange > 0),
      k_neg = sum(log2FoldChange < 0),
      .groups = "drop"
    )
  
  # Get meta analysis
  meta_df <- 
    meta_path |> 
    vroom::vroom() |>
    dplyr::mutate(fdr = stats::p.adjust(pval, method = "BH"))
  
  # Calculate score
  scored <- meta_df |>
    dplyr::select(gene_symbol, TE, pval, fdr) |>
    dplyr::inner_join(votecount, by = "gene_symbol") |>
    dplyr::mutate(
      meta_sign = sign(TE),
      # Fraction of studies going the same way as the meta-analysis
      frac_agree = dplyr::if_else(meta_sign > 0, k_pos, k_neg) / k,
      # Rescale so 50% agreement = 0, 100% = 1
      agree_weight = base::pmax(0, (frac_agree - 0.5) / 0.5),
      # P-value or very small number to avoid log(0)
      fdr_log = -log10(base::pmax(fdr, 2.225074e-308)), 
      # Calculate score
      score = meta_sign * fdr_log * agree_weight)
  
  # save
  vroom::vroom_write(scored, out_file, delim = ",")
}


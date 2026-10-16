# Meta analysis of DEGs ---------------------------------------------------
#' Load deseq2 result as dataframe
#'
#' @param deseq_path path to deseq 2 results
#' @param meta_path path to meta data results
#' @param target target cell type, e.g. beta
#'
#' @returns a dataframe 
load_deseq2_results <- function(deseq_path, meta_path, target){
  res <- vroom::vroom(deseq_path,
                      show_col_types = F,
                      col_select = c(gene_symbol, TE = log2FoldChange, seTE = lfcSE, padj, target, reference, dataset, t2d, nd, pre))
  
  meta <- vroom::vroom(meta_path, show_col_types = F) |>
    dplyr::rename(group = dplyr::all_of(paste0(target, "_vs_other"))) |>
    dplyr::count(dataset, group) |>
    tidyr::pivot_wider(names_from = group, values_from = n) |>
    dplyr::rename(ne = dplyr::all_of(target), nc = other)
  
  res <- res |> dplyr::left_join(meta, by = "dataset")
  return(res)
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
    dataset = "Random effects (HK-IQ)",
    TE = m$TE.random,
    se = m$seTE.random,
    lower = m$lower.random,
    upper = m$upper.random,
    n.e = sum(m$n.e),
    n.c = sum(m$n.c),
    weight = 100,
    type = "pooled",
    I2 = m$I2,
    tau = m$tau
  )
  
  dat <- studies |>
    dplyr::arrange(TE) |>
    dplyr::bind_rows(pooled) |>
    dplyr::mutate(
      dataset = fct_rev(fct_inorder(dataset)),   # keep current order, pooled at bottom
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
    tibble(omitted = "None (all studies)",
           TE = m$TE.pooled, se = m$seTE.pooled,
           lower = m$lower.pooled, upper = m$upper.pooled,
           pval = m$pval.pooled, tau2 = m$tau2.pooled, I2 = m$I2.pooled, 
           type    = "pooled")
  
  dat <- loo |>
    dplyr::arrange(TE) |>
    dplyr::bind_rows(pooled) |>
    dplyr::mutate(
      omitted = fct_rev(fct_inorder(omitted)),   # keep current order, pooled at bottom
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
process_gene <- function(df) {
  m   <- meta::metagen(
    TE = TE, seTE = seTE, studlab = dataset, data = df, n.e = ne, n.c = nc,
    method.tau = "DL", prediction = FALSE, common = FALSE, random = TRUE,
    method.random.ci = "HK", adhoc.hakn.ci = "IQWiG6")
  loo <- meta::metainf(m, pooled = "random")
  
  tibble::tibble(
    pooled_data = list(dplyr::bind_cols(meta::metabind(list(m))$data,
                                        direction_agreement(m))),
    forest_meta = list(forest_plot_meta(m)),
    forest_loo  = list(forest_plot_loo(loo))
  )
}

#' meta analysis and loo for one gene
#'
#' @param deseq_path path to deseq results
#' @param meta_path path to meta data
#' @param target target cell type e.g. "beta"
#'
#' @returns a nested data frame
run_metagen_deseq2 <- function(deseq_path, meta_path, target) {
  load_deseq2_results(deseq_path, meta_path, target = target) |>
    tidyr::drop_na(padj) |>
    tidyr::nest(.by = "gene_symbol") |>
    dplyr::filter(purrr::map_int(data, nrow) > 1) |>
    dplyr::mutate(
      res = furrr::future_map(
        data, process_gene,
        .options = furrr::furrr_options(scheduling = 20))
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
process_and_save <- function(deseq_path, target, meta_path, save_path, overwrite = FALSE) {
  out <- \(sub, ext) file.path(save_path, sub, paste0(target, ".", ext))
  
  if (!overwrite && file.exists(out("meta_forest_loo", "csv"))) {
    message("Already exists - skipping ", target)
    return(invisible(NULL))
  }
  
  message("Processing: ", target)
  
  output <- run_metagen_deseq2(deseq_path, meta_path, target)
  
  purrr::walk2(
    c("pooled_data", "forest_meta", "forest_loo"),
    c("meta_pooled", "meta_forest", "meta_forest_loo"),
    \(col, sub) vroom::vroom_write(unnest_gene(output, col), out(sub, "csv"), delim = ",")
  )
  
  invisible(NULL)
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


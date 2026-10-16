#' run Deseq2 LRT for one PC at a time
#'
#' @param pc Character, e.g. "PC4"
#' @param adjust_pc vector of characters with pcs to adjust for
#' @param counts Dataframe with pseudobulk counts per donor
#' @param meta Dataframe with meta data (pcs)
#'
#' @returns A dataframe with results
run_lrt <- function(pc, adjust_pc, counts, meta) {
  
  reduced <- as.formula(paste("~", paste(adjust_pc, collapse = " + ")))
  full <- as.formula(paste("~", paste(c(adjust_pc, pc), collapse = " + ")))
  
  dds  <- DESeq2::DESeqDataSetFromMatrix(counts, colData = meta, design = full)
  dds  <- DESeq2::DESeq(dds, test = "LRT", reduced = reduced, quiet = T)
  res  <- DESeq2::results(dds, name = pc) 
  
  res <- as.data.frame(res) |>
    tibble::rownames_to_column("gene_symbol") |>
    dplyr::mutate(PC = pc,
                  direction = dplyr::case_when(log2FoldChange > 0 ~ "+",
                                               log2FoldChange < 0 ~ "-")) 
  return(res)
}

#' For each cell type run LRT for each pc and save
#'
#' @param counts_path Path to pseudobulk counts (csv)
#' @param meta_path Path to meta data file (csv)
#' @param adjust_pc Vector of characters with pcs to adjust for
#' @param test_pc Vector of characters with pcs to test
#' @param cell_type Character (Cell type name)
#' @param save_path Path to save output
#' @param overwrite Should excisting file me overwritten?
#'
#' @returns Nothing, output it saved as csv
pca_associated_genes <- function(counts_path, meta_path, adjust_pc, test_pc, cell_type, save_path, overwrite = F){
  
  # does it already exist?
  out <- \(sub, ext) file.path(save_path, sub, paste0(cell_type, ".", ext))
  
  if (!overwrite && file.exists(out("pc_associated_genes", "csv"))) {
    message("Already exists - skipping ", cell_type)
    return(invisible(NULL))
  }
  
  # Load data
  counts <- vroom::vroom(counts_path, show_col_types = F) |> 
    tibble::column_to_rownames("gene_symbol")
  meta <- vroom::vroom(meta_path, show_col_types = F) |> 
    tibble::column_to_rownames("ic_id_donor_overall")
  
  stopifnot(identical(colnames(counts), rownames(meta)))
  
  # test each pc
  pc_test <- test_pc |> 
    furrr::future_map(\(pc){run_lrt(pc = pc, 
                                    adjust_pc = adjust_pc, 
                                    counts = counts, 
                                    meta = meta)},
                      .options = furrr::furrr_options(seed = 1000)) |> 
    purrr::list_rbind() |> 
    vroom::vroom_write(out("pc_associated_genes", "csv"), delim = ",")
  
  invisible(NULL)
}
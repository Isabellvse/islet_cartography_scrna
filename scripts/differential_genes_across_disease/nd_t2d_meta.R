# Description -------------------------------------------------------------
# Identify differential expressed genes between disease groups for each cell type 

# Setup -------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
base::source(here::here("islet_cartography_scrna/scripts/misc/marker_genes_functions.R"))
set.seed(1000)
iridescent <- khroma::color("iridescent")

base_path <- here::here("islet_cartography_scrna/data/differential_genes_across_disease")
dir.create(base_path, showWarnings = FALSE)
dir.create(paste0(base_path, "/", "nd_t2d"), showWarnings = FALSE)
dir.create(paste0(base_path, "/", "nd_t2d/meta_analysis"), showWarnings = FALSE)
dir.create(paste0(base_path, "/", "nd_t2d/evidence_score"), showWarnings = FALSE)
dir.create(paste0(base_path, "/", "nd_t2d/plots"), showWarnings = FALSE)
dir.create(paste0(base_path, "/", "nd_t2d_norm_counts"), showWarnings = FALSE)
dir.create(paste0(base_path, "/", "nd_t2d_norm_counts/files"), showWarnings = FALSE)
dir.create(paste0(base_path, "/", "nd_t2d_norm_counts/summary_files"), showWarnings = FALSE)
dir.create(paste0(base_path, "/", "nd_t2d_norm_counts"), showWarnings = FALSE)

library(furrr)
plan(multisession, workers = 40)

# Meta analysis diff genes ------------------------------------------------
# Path for deg results
df_paths <- base::list.files(path = paste0(base_path, "/nd_t2d"),
                             pattern = ".csv", 
                             full.names = T) |> 
  purrr::set_names(\(vec) (base::basename(vec) |>  
                             stringr::str_remove(".csv")))
# Meta analysis
df_paths |> 
  purrr::iwalk(\(x, idx) purrr::possibly(process_and_save,
                                         otherwise = NA, 
                                         quiet = FALSE)(
    path = x, 
    name = idx, 
    save_path = paste0(base_path, "/nd_t2d/meta_analysis"),
    p_col = padj,
    n.e = "t2d",
    n.c = "nd"
  )
)

# Evidence score ----------------------------------------------------------
# Path for degs
df_paths <- base::list.files(path = paste0(base_path, "/nd_t2d"),
                             pattern = ".csv", 
                             full.names = T) |> 
  purrr::set_names(\(vec) (base::basename(vec) |>  
                             stringr::str_remove(".csv")))
# Meta analysis results paths
meta_paths <- base::list.files(path = paste0(base_path, "/nd_t2d/meta_analysis"),
                               pattern = "*.csv", 
                               full.names = T) |> 
  purrr::set_names(\(vec) (base::basename(vec) |>  
                             stringr::str_remove(".csv")))
# Cell types
cell_types <- names(meta_paths)

# Calculate evidence score
purrr::walk(cell_types, \(cell_type)
            purrr::possibly(directional_evidence_score,
                            otherwise = NA,
                            quiet = FALSE)(raw_path = df_paths[[cell_type]], 
                             meta_path = meta_paths[[cell_type]], 
                             save_path = paste0(base_path, "/nd_t2d/evidence_score"),
                             name = cell_type))

# Look at meta analysis data ----------------------------------------------
score <- base::list.files(path = paste0(base_path, "/nd_t2d/evidence_score"),
                          pattern = ".csv", 
                          full.names = T) |> 
  purrr::set_names(\(vec) (base::basename(vec) |>  
                             stringr::str_remove(".csv")))

meta_list <- purrr::map(score, vroom::vroom)
meta_list[["beta"]]
# Diagnostic plots --------------------------------------------------------
score <- base::list.files(path = paste0(base_path, "/nd_t2d/evidence_score"),
                             pattern = ".csv", 
                             full.names = T) |> 
  purrr::set_names(\(vec) (base::basename(vec) |>  
                             stringr::str_remove(".csv")))

# Volcano plot
pdf(paste0(base_path, "/", "nd_t2d/plots/volcano_plots.pdf"),
    width = 7, 
    height = 3)
score |> 
  purrr::imap(\(path, cell_type){
    
    # Get score data - only genes in more than 4 datasets
    df <- vroom::vroom(path) |> 
      dplyr::mutate(
        direction = dplyr::case_when(
          fdr <= 0.05 & TE > 0 ~ "up",
          fdr <= 0.05 & TE < 0 ~ "down",
          .default = "ns"
        )
      )
    
    # Get top genes
    topn <- df |>
      dplyr::filter(direction != "ns") |>
      dplyr::group_by(direction) |>
      dplyr::slice_max(abs(score), n = 10, with_ties = FALSE) |>
      dplyr::ungroup() |>
      dplyr::transmute(gene_symbol, gene_label = gene_symbol)
    
    # Total number of genes
    n_genes <- df |> 
      dplyr::filter(fdr <= 0.05) |> 
      dplyr::tally() |> 
      dplyr::pull(n)
    
    vik <- khroma::color("vik")
    
    p_score <- df |>
      dplyr::left_join(topn, by = "gene_symbol") |>
      ggplot2::ggplot(ggplot2::aes(x = TE, y = fdr_log, fill = score, label = gene_label)) +
      ggrastr::geom_point_rast(shape = 21, colour = "grey30", stroke = 0.2) +
      ggplot2::scale_fill_gradientn(
        colors = vik(256),
        limits = c(-20, 20),
        scales::rescale(c(-20, 0, 20)), 
        oob = scales::squish, 
        name = "Directional\nevidence\nscore"
      )+
      ggplot2::geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
      ggplot2::geom_vline(xintercept = 0, colour = "grey60") +
      ggrepel::geom_text_repel(max.overlaps = Inf, na.rm = TRUE, size = 1,
                               min.segment.length = 0) +
      scale_y_continuous(limits = c(0, 5), oob = scales::squish) +
      scale_x_continuous(limits = c(-5, 5), oob = scales::squish) +
      ggplot2::labs(title = stringr::str_to_title(cell_type),
                    subtitle = paste0("Number of significant genes ", n_genes),
                    x = expression(log[2](FoldChange)), 
                    y = expression(-log[10](FDR))) +
      my_theme()
    
    p_dataset <- df |>
      dplyr::left_join(topn, by = "gene_symbol") |>
      ggplot2::ggplot(ggplot2::aes(x = TE, y = fdr_log, fill = k, label = gene_label)) +
      ggrastr::geom_point_rast(shape = 21, colour = "grey30", stroke = 0.2) +
      ggplot2::scale_fill_gradientn(
        colors = iridescent(256),
        limits = c(0,7),
        values = scales::rescale(c(0,7)),
        oob = scales::squish, name = "Number\nof\nstudies"
      ) +
      ggplot2::geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
      ggplot2::geom_vline(xintercept = 0, colour = "grey60") +
      ggrepel::geom_text_repel(max.overlaps = Inf, na.rm = TRUE, size = 1,
                               min.segment.length = 0) +
      scale_y_continuous(limits = c(0, 5), oob = scales::squish) +
      scale_x_continuous(limits = c(-5, 5), oob = scales::squish) +
      ggplot2::labs(title = stringr::str_to_title(cell_type),
                    subtitle = paste0("Number of significant genes ", n_genes),
                    x = expression(-log[2](FoldChange)), 
                    y = expression(log[10](FDR))) +
      my_theme()
    
    p_score + p_dataset + plot_layout(axis_titles = "collect")
  })
dev.off()
# http://varianceexplained.org/statistics/interpreting-pvalue-histogram/



# Looking at p-values -----------------------------------------------------
# per dataset
pdf(paste0(base_path, "/", "nd_t2d/plots/p_value_per_dataset.pdf"),
    width = 2, height = 2)
df_paths |> 
  purrr::imap(\(path, cell_type){
    fill_color = cell_type_colors[[cell_type]]
    path |> 
      vroom::vroom() |> 
      base::split(~dataset) |> 
      purrr::imap(\(ds, name){
        ds |> 
        ggplot2::ggplot(ggplot2::aes(x = pvalue)) +
        ggplot2::geom_histogram(bins = 50, fill = fill_color) +
        ggplot2::labs(title = paste0(cell_type, " ", name)) +
        my_theme()})
  })
dev.off()

# pvalue analysis
pdf(paste0(base_path, "/", "nd_t2d/plots/p_value_meta_analysis.pdf"),
    width = 2, height = 2)
score |> 
  purrr::imap(\(path, cell_type){
    fill_color = cell_type_colors[[cell_type]]
    path |> 
      vroom::vroom() |> 
      ggplot2::ggplot(ggplot2::aes(x = pval)) +
      ggplot2::geom_histogram(bins = 50, fill = fill_color) +
      ggplot2::labs(title = cell_type) +
      my_theme()
  })
dev.off()


# look at fold change -----------------------------------------------------
# per dataset
pdf(paste0(base_path, "/", "nd_t2d/plots/log2FC_per_dataset.pdf"),
    width = 2, height = 2)
df_paths |> 
  purrr::imap(\(path, cell_type){
    fill_color = cell_type_colors[[cell_type]]
    path |> 
      vroom::vroom() |> 
      base::split(~dataset) |> 
      purrr::imap(\(ds, name){
        ds |> 
          ggplot2::ggplot(ggplot2::aes(x = log2FoldChange)) +
          ggplot2::geom_histogram(bins = 50, fill = fill_color) +
          ggplot2::labs(title = paste0(cell_type, " ", name)) +
          my_theme()})
  })
dev.off()

# log2fcanalysis
pdf(paste0(base_path, "/", "nd_t2d/plots/log2FC_meta_analysis.pdf"),
    width = 2, height = 2)
score |> 
  purrr::imap(\(path, cell_type){
    fill_color = cell_type_colors[[cell_type]]
    path |> 
      vroom::vroom() |> 
      ggplot2::ggplot(ggplot2::aes(x = TE)) +
      ggplot2::geom_histogram(bins = 50, fill = fill_color) +
      ggplot2::labs(title = cell_type) +
      my_theme()
  })
dev.off()

# look at number of donors -----------------------------------------------------
# per dataset
pdf(paste0(base_path, "/", "nd_t2d/plots/n_donor_distribution.pdf"),
    width = 4, height = 2)
df_paths |> 
  purrr::imap(\(path, cell_type){
    fill_color = cell_type_colors[[cell_type]]
    path |> 
      vroom::vroom() |> 
      dplyr::select(t2d, nd) |> 
      tidyr::pivot_longer(cols = tidyselect::everything()) |> 
      ggplot2::ggplot(ggplot2::aes(x = value)) +
      ggplot2::geom_histogram(bins = 50, fill = fill_color) +
      ggplot2::labs(title = paste0(cell_type)) +
      ggplot2::facet_wrap(~name) +
      ggplot2::scale_x_continuous(limits = ~range(.x, 0)) +
          my_theme()
  })
dev.off()

# Number of datasets ------------------------------------------------------
pdf(paste0(base_path, "/", "nd_t2d/plots/ndatasets_meta_analysis.pdf"),
    width = 2, height = 2)
score |> 
  purrr::imap(\(path, cell_type){
    fill_color = cell_type_colors[[cell_type]]
    path |> 
      vroom::vroom() |> 
      ggplot2::ggplot(ggplot2::aes(x = k)) +
      ggplot2::geom_histogram(bins = 50, fill = fill_color) +
      ggplot2::labs(title = cell_type) +
      my_theme()
  })
dev.off()

# GSEA --------------------------------------------------------------------
msigdbr::msigdbr_collections()
gene_sets_df <- msigdbr::msigdbr(species = 'Homo sapiens', db_species = "HS", collection = "H")
beta <- vroom::vroom(score[["alpha"]])
vec <- setNames(beta$TE, beta$gene_symbol)
vec_sort <- BiocGenerics::sort(vec, decreasing = TRUE)

gene_sets <- gene_sets_df |> 
  base::split(~ gs_name) |> 
  purrr::map(~ dplyr::pull(., gene_symbol))

library(enrichR)
websiteLive <- getOption("enrichR.live")

if (websiteLive) {
  listEnrichrSites()
  setEnrichrSite("Enrichr") # Human genes
}

if (websiteLive) {
  dbs <- listEnrichrDbs()
  head(dbs)
}

gene_sets <- purrr::map(dbs$libraryName[grepl("KEGG_2026", dbs$libraryName)], enrichR:::.read_gmt) |> 
  purrr::list_flatten()

GSEAres <- fgsea::fgseaMultilevel(pathways = gene_sets,
                                  minSize = 50,
                                  maxSize = 500,
                 stats = vec_sort,
                 nPermSimple = 10000,
                 nproc = 10) # for parallelisation

sum(GSEAres[, padj < 0.1])
sum(GSEAres[, pval < 0.1])

print(GSEAres |> dplyr::arrange(pval, desc(NES)) |> head(30))

fgsea::plotEnrichment(gene_sets[[head(GSEAres[order(padj), ], 1)$pathway]],
               vec_sort) + 
  labs(title = head(GSEAres[order(padj), ], 1)$pathway)

alpha <- vroom::vroom(here::here("islet_cartography_scrna/data/differential_genes_across_disease/nd_t2d_all/beta.csv"))

test <- alpha |> dplyr::filter(padj <= 0.05)


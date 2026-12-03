# Description -------------------------------------------------------------
# Look at beta cells
# Setup -------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
set.seed(1000)
vik <- khroma::color("vik")
iridescent <- khroma::color("iridescent")
base_path <- here::here("islet_cartography_scrna/data/differential_genes_across_disease/nd_t2d_per_dataset")

# load --------------------------------------------------------------------
meta_res <- vroom::vroom(
  here::here("islet_cartography_scrna/data/differential_genes_across_disease/nd_t2d_per_dataset/meta_pooled/beta.csv"))

# Only look at genes found in 4 or more than 4 datasets
meta_fdr <- meta_res |> 
  dplyr::filter(!warned, k >=4) |> 
  dplyr::mutate(fdr = stats::p.adjust(pval, method = "fdr"),
                sig = dplyr::if_else(fdr <= 0.05, "TRUE", "FALSE"))

pdf(here::here("islet_cartography_scrna/data/differential_genes_across_disease/nd_t2d_per_dataset/plots/beta_volcano.pdf"),
               width = 2, height = 2)

genes_to_label <- c("PPP1R1A")

meta_fdr |>
  ggplot2::ggplot(ggplot2::aes(x = TE, y = -log10(fdr), color = k)) +
  ggrastr::geom_point_rast(size = 0.1, raster.dpi = 300) +
  ggplot2::geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  ggplot2::geom_vline(xintercept = 0, colour = "grey60") +
  # highlight the point(s)
  ggplot2::geom_point(
    data = \(d) dplyr::filter(d, gene_symbol %in% genes_to_label),
    shape = 21, size = 2, colour = "black", fill = NA, stroke = 0.6) +
  # label only those genes
  ggrepel::geom_label_repel(
    data = \(d) dplyr::filter(d, gene_symbol %in% genes_to_label),
    ggplot2::aes(label = gene_symbol),
    colour = "black", fill = "white", size = 3,
    min.segment.length = 0, box.padding = 0.5, max.overlaps = Inf) +
  ggplot2::labs(x = expression(log[2](FoldChange)),
                y = expression(-log[10](FDR))) +
  ggplot2::scale_color_gradientn(
    colors = iridescent(256), limits = c(0, 6), oob = scales::squish,
    name = "Number of datasets") +
  ggplot2::scale_y_continuous(limits = c(0, 5), oob = scales::squish) +
  ggplot2::scale_x_continuous(limits = c(-1, 1), oob = scales::squish) +
  my_theme()
dev.off()


# plot forest -------------------------------------------------------------
genes_to_plot <- meta_fdr |> 
  dplyr::filter(sig == "TRUE") |> 
  dplyr::pull(gene_symbol)

pdf(here::here("islet_cartography_scrna/data/differential_genes_across_disease/nd_t2d_per_dataset/plots/beta_sig_genes_forest.pdf"),
    width = 5, height = 2)
vroom::vroom(here::here("islet_cartography_scrna/data/differential_genes_across_disease/nd_t2d_per_dataset/meta_forest/beta.csv")) |> 
  dplyr::filter(gene_symbol %in% genes_to_plot) |> 
  tidyr::nest(.by = gene_symbol) |> 
  dplyr::mutate(plot = purrr::map2(data, gene_symbol, \(df, g)
                              df |> 
                                dplyr::mutate(dataset = factor(dataset, levels = rev(dataset))) |> 
                                meta_forest_plot(title = g, x_axis = expression(-log[10](FDR))))) |> 
  dplyr::pull(plot) |> 
  print()

dev.off()

pdf(here::here("islet_cartography_scrna/data/differential_genes_across_disease/nd_t2d_per_dataset/plots/beta_sig_gene_loo.pdf"),
    width = 5, height = 2)
vroom::vroom(here::here("islet_cartography_scrna/data/differential_genes_across_disease/nd_t2d_per_dataset/meta_forest_loo/beta.csv")) |> 
  dplyr::filter(gene_symbol %in% genes_to_plot) |> 
  tidyr::nest(.by = gene_symbol) |> 
  dplyr::mutate(plot = purrr::map2(data, gene_symbol, \(df, g)
                                   df |> 
                                     dplyr::mutate(omitted = factor(omitted, levels = rev(omitted))) |> 
                                     loo_forest_plot(title = g, x_axis = expression(-log[10](FDR))))) |> 
  dplyr::pull(plot) |> 
  print()

dev.off()

# GSEA --------------------------------------------------------------------
library(fgsea)
library(data.table)
set.seed(1000)

# 1. Ranked statistic (unchanged) -------------------------------------------
ranked <- meta_fdr |>
  dplyr::mutate(stat = TE) |>
  dplyr::filter(is.finite(stat), !is.na(gene_symbol)) |>
  dplyr::distinct(gene_symbol, .keep_all = TRUE)

vec_sort <- sort(setNames(ranked$stat, ranked$gene_symbol), decreasing = TRUE)
stopifnot(!anyDuplicated(names(vec_sort)), !anyNA(vec_sort))

# 2. Enrichr libraries ----------------------------------------------------------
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

# Edit to names that exist in listEnrichrDbs()
libs <- c("KEGG_2026", "WikiPathways_2024_Human", "MSigDB_Hallmark_2020", "GO_Molecular_Function_2026", "GO_Biological_Process_2026",
          "Reactome_Pathways_2024", "OMIM_Disease", "Disease_Signatures_from_GEO_down_2014", "UK_Biobank_GWAS_v1",
          "PanglaoDB_Augmented_2021", "Azimuth_Cell_Types_2021", "HDSigDB_Human_2021", "Tabula_Sapiens", "MAGMA_Drugs_and_Diseases")

stopifnot(all(libs %in% enrichR::listEnrichrDbs()$libraryName))

read_enrichr <- function(lib) {
  url <- paste0("https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=", lib)
  tmp <- tempfile(fileext = ".gmt")
  utils::download.file(url, tmp, quiet = TRUE)
  sets <- fgsea::gmtPathways(tmp)
  # strip weights some libraries append, e.g. "GENE,1.0"
  sets <- lapply(sets, \(g) unique(sub(",.*$", "", g)))
  sets[lengths(sets) > 0]
}

collections <- setNames(lapply(libs, read_enrichr), libs)


marker_sets <- list(
  acinar = c("CTRB1","KLK1","RBPJL","PTF1A","CELA3A","PRSS1","SPINK1","ZG16","CEL","CELA2A",
             "CPB1","CELA1","RNASE1","AMY2B","CPA2","CPA1","CELA3B","PNLIP","CTRB2","PLA2G1B",
             "PRSS2","CLPS","REG1A","SYCN","PNLIPRP1","CTRC","REG3A","SERPINA3","PRSS3","REG1B",
             "CFB","GDF15","MUC1","C15ORF48","DUOXA2","AKR1C3","OLFM4","GSTA1","LGALS2","PDZK1IP1",
             "RARRES2","CXCL17","UBD","GSTA2","ANPEP","LYZ","ANGPTL4","ALDOB"),
  acinar_i = c("RBPJL","CHRM3","LRIG1","INSR","FOXP2","CHN2","DTNA","SDK1","MAP3K5","CAMK1D"),
  acinar_reg = c("REG3A","REG3G","REG1B","REG1A"),
  acinar_s = c("CPB1","CPA1","PRSS3","PRSS1","AMY2A","CELA2A","CELA3A","CELA3B","CTRB1","CTRB2",
               "CLPS","PNLIP","SPINK1","CTRC","CPA2","ANXA4"),
  endothelial = c("PECAM1","ICAM1","ITGB3","SELE","VCAM1","MCAM","PROCR","TEK","FLT4","APLN",
                  "VWF","NOS3","THBD","PLVAP","ACKR1","SLCO1C1","TMEM100","ADGRF5","ABCG2","PODXL",
                  "NOSTRIN","MFSD2A","ACVRL1","AQP1","MYLK","RASIP1","FLI1","TIE1","APLNR","NRP2",
                  "ADAMTS1","RPRM","FABP4","GPIHBP1","FHL2","LOX","KLK1","ARHGEF15","CARD10","CLEC14A",
                  "DLL4","ESM1","GIMAP5","MMRN2","NOTCH4","NPR1","PRKCH","RASGRP3","ROBO4","SCARF1",
                  "SOX18","SOX7","SPNS2","THSD1","APOLD1","EMP1","CD36","RNASE1","CTGF","HYAL2",
                  "CLEC4G","GPR182","F8","RBP7","CALCRL","FOXF1","CASZ1","AQP7","TCF15","CD300LG",
                  "BTNL9","MEOX2","ERG","HEXIM1","GLYCAM1","CD55","MMRN1","C7","RAMP3","VEGFC",
                  "GJA5","HEY1","RND1","BDP1","CD46","MEOX1","CCL19","MADCAM1","CYP1B1","IRX3",
                  "BIRC2","LYVE1","SEMA3D","EMCN","WFDC1","ADGRL4","VWA1","ECE1","PTPRB","CLDN5",
                  "TBX1","SEMA7A","FOXF2","PDGFB","ECSCR","ELK3","CDH5","PLEC","STAB1","TGFBR2",
                  "CD93","CXCL1","RGS5","SLC7A5","ENG","KDR","SLC2A1","EGFL7","FLT1","EPAS1",
                  "EDNRB","KCNJ8","CD82","CHST1","PLAC8","TSPAN8","ETS1","CD34","PDPN","PROX1",
                  "EHD3","SRGN","S100A10","CLIC4","USHBP1","MYF6","OIT3","IL1A","BMP2","C1QTNF1",
                  "PCDH12","DPP4","IGFBP7","PALMD","POSTN","BMX","SLC38A5","XDH","SPARC","MGLL",
                  "SLC9A3R2","RGCC","ICAM2","MGP","SPARCL1","TM4SF1","ID1","ADIRF","CD9","SRPX",
                  "ID3","CAV1","GNG11","HSPG2","CCL14","CLEC1B","FCN2","S100A13","FCN3","CRHBP",
                  "IFI27","CCL23","SGK1","DNASE1L3","LIFR","PCAT19","CDKN1C","INMT","PTGDS","TIMP3",
                  "GPM6A","FAM167B","LTC4S","STAB2"),
  islet_endothelial = c("ACE","PASK","F2RL3","ESM1","CXCR4","ACKR3","UNC5B","LAMA4","CREM","COL13A1",
                        "NKX2-3","ANGPTL2","THBS1"),
  acinar_endothelial = c("AQP1","CCL14","JUN","FOS","FOSB","CD74","KLF4","KLF2","ATOH8","GPIHBP1"),
  pericyte = c("LAMA2","NG2","PECAM1","PDGFRB","CSPG4","ANPEP","ACTA2","DES","RGS5","ABCC9",
               "KCNJ8","CD248","DLK1","TEK","NOTCH3","ANGPT1","ZIC1","HIGD1B","MCAM","COLEC11",
               "VTN","STEAP4","ATP13A5","AOC3","ANGPT2","INPP4B","VIM","PTH1R","IFITM1","TBX18",
               "NT5E","MFGE8","ALPL","COL1A1","MYO1B","COG7","P2RY14","HEYL","GNB4","MSX1","CTGF"),
  ductal_mucin = c("CDKN1A","ADIRF","ANXA1","FOXC1","PLAT","TMPRSS4","SEN","GPRC5A","MUC20","CXCL17",
                   "AREG","ADGRF1","CEACAM","CLDN","IGFBP3","DHRS9","LCN2","SLPI","LF3","TXNIP",
                   "MGST1","CLDN4","SDC1","MUC1","AKR1C3","TM4SF4","PMP3","SPINK1","TSPAN8","ASS1",
                   "APOE","ALDH2","ALOX5","GDA","DUOX2","DUOXA2","LGALS3","TMEM176A","TFF2","CALM4",
                   "TM9SF4","PDGFR","CDH19","FGF19","ID2","LYZ","GSTA1","CXCL3","UCA1","AKR1B10"),
  ductal = c("CFTR","HNF1B","KRT20","MUC1","AMBP","HHEX","ANXA4","SPP1","PDX1","SERPINA3",
             "CFB","GDF15","AKR1C3","MMP7","DEFB1","SERPING1","TSPAN8","CLDN10","SLPI","SERPINA5",
             "PIGR","CLDN1","LGALS4","PERP","PDLIM3","WFDC2","SLC3A1","AQP1","ALDH1A3","VTCN1",
             "KRT19","TFF1","TFF2","KRT7","CLDN4","LAMB3","TACSTD2","CCL2","DCDC2","CXCL2",
             "CTSH","S100A10"),
  schwann = c("NGFR","CDH19","UCN2","SOX10","S100A1","PLP1","TSPAN11","WNT16","SOX2","TFAP2A"),
  stellate = c("RGS5","PDGFRA","INHBA","TGFB1","COL6A1","MMP11","FN1","COL4A1","COL6A2","MGP",
               "COL3A1","SPARC","COL1A1","TIMP3","TNFAIP6","COL1A2","SFRP2","COL6A3","THY1"),
  stellate_q = c("RGS5","C11ORF96","FABP4","CSRP2","IL24","ADIRF","NDUFA4L2","GPX3","IGFBP4","ESAM",
                 "CYGB","PLIN2"),
  stellate_a = c("COL1A1","COL1A2","COL6A3","COL3A1","TIMP3","TIMP1","CTHRC1","SFRP2","BGN","LUM",
                 "ACAT2","MMP3","VCAN","ABEP1","TIMP1"),
  myeloid = c("MARCO","APOE","CD14","HLA-DRA","SPP1","LY6E","C1QC","CCR2","FCN1","CLEC9A",
              "BATF3","IRF8","IDO1","XCR1","CD1C","FCER1A","TCR7","IRF7","GZMB","LILRA4",
              "CD207","CD1A1","GOS2","FCGR3B","S100A8","CXCR2"),
  mast = c("CD16","CD32","CD34","CD63","ENPP3","FCER1","ITGA4","ITGB7","KIT","VCAM1",
           "KIT","TPSAB1","CPA3","HDC"),
  cycling = c("UBE2C","TOP2A","CDK1","BIRC5","PBK","CDKN3","MKI67","CDC20","CCNB2","CDCA3"),
  alpha = c("TMEM176A","SLC7A2","FAP","FXYD5","FXYD3","SMIM24","PLIN3","TMEM176B","GCG","GLS",
            "PAPPA2","RGS4","TTR","CYSTM1","CLU","PCSK2","F10","VGF","PALLD","PEMT",
            "CFC1","LOXL4","PLCE1","GC","ITGB1","CRYBA2","ALDH1A1","B2M","SPINT2","TM4SF4",
            "IRX2","NAA20","MUC13","KCTD12","HIGD1A","DPP4","HLA-E","HLA-A","GPX3","RNASEK"),
  beta = c("ABCC8","SYT13","RRAGD","TIMP2","CASR","HERPUD1","TGFBR3","PFN2","ATP2A3","ENO1",
           "WSCD2","TNS1","SCGN","ARG2","ERO1B","GNAS","PEBP1","KCNK16","HSP90AB1","ITPR3",
           "SCD","RPL3","DHRS7","DHRS2","SCG3","SLC39A14","STX1A","NPTX2","TSPAN13","PRUNE2",
           "GLIS3","HSPA8","LDHB","SERINC1","PERP","PHACTR2","VEGFA","RPL24","PRDX1","TSPAN1",
           "IAPP","RPL5","PFKFB2","CDKN1A","RPL23","DNAJB9","CDKN1C","INS-IGF2","C1QL1","SLC6A6",
           "MAP1B","MTUS2","PEMT","YWHAQ","PPP1R1A","GAD2","RPS6","SORL1","FXYD2","RBP4",
           "HADH","PDX1","WARS1","ADCYAP1","RGS16","SUSD4","TPM3","ARL6IP5","SCD5","OTULINL",
           "SHISAL2B","G3BP1","RPL7","GSN","SURF4","RPL7A","RPS3","ALDOA","G6PC2","UCHL1",
           "CYP2U1","DBI","ELMO1","EIF4A2","NKX6-1","SLC30A8","CYYR1","IGF2","ENTPD3","P2RY1",
           "ALCAM","TMEM37","PTEN","CNP","RPL4","CIROZ","PCSK1","NECTIN3","SELENOW","MXRA7",
           "MAFA","PLCXD3","CADM1","ROBO2","DLK1","RPS23","SAMD11","PSAP","RPS4X","PAPSS2",
           "MT-CYB","MT-ND2","MT-CO1","MT-ND3","MT-ND4","MT-ND1","MT-CO3","MAFB","TMEM150C","INS",
           "RPL17"),
  delta = c("ETV1","BAIAP3","CD9","ISL1","PLEKHB1","VIM","ANK1","TIMP2","CASR","SYNE2",
            "CBLN4","VMP1","ABCC9","NLRP1","SLC17A6","DHRS2","NDRG4","CALB1","NPTX2","UNC5B",
            "MDK","SLC38A1","NCOA7","ARFGEF3","DPYSL3","BCHE","MLPH","PAPPA2","OPRD1","LEPR",
            "PRG4","RGS2","ADGRL2","BHLHE41","EDN3","MTUS1","AKAP12","PDLIM4","LDHA","EHF",
            "PKIB","SORL1","RBP4","HADH","AMIGO2","SCD5","HHEX","CPB1","ABI3BP","CXADR",
            "SST","TPPP3","DIRAS3","FRZB","PSIP1","AQP3","LRFN5","GABRB3","SEC11C","MS4A8",
            "EEIG1","RASSF6","PCSK1","ERBB4","CADM1","PCP4","FFAR4","EYS","SERPINA1","S100A6",
            "F5","TMSB4X","C22ORF42","GPX3","TENM3"),
  gamma = c("ARX","THSD7A","ETV1","PAX6","ABCC9","FGFR1","SLC4A4","ABCB1","CALB1","STMN2",
            "CHN2","TMEM176B","SLC6A4","PPY","DPYSL3","ID2","SCGB2A1","ID1","AKAP12","CHRM3",
            "MEIS2","FXYD2","GCNT3","GC","TMEM47","SPOCK1","CPB1","SPINK1","CARTPT","AQP3",
            "AMOTL1","BMERB1","PXK","TM4SF4","SEMA3E","SCG2","ID4","SERTM1","PTP4A3","SLITRK6",
            "S100A10","INPP5F","PEG10","FXYD6-FXYD2","TXNIP"),
  epsilon = c("BHMT","VSTM2L","PHGR1","TM4SF5","ANXA13","ASGR1","DEFB1","GHRL","COL22A1","OLFML3",
              "ACSL1","FRZB","PHGR1")
)

# Match to the ranking's spelling (case-insensitive); genes not in the ranking drop out
rank_names <- names(vec_sort)
cell_type_markers <- lapply(marker_sets, \(g) {
  g <- unique(toupper(g))
  as.character(stats::na.omit(rank_names[match(g, toupper(rank_names))]))
})

# Coverage report
purrr::imap_dfr(marker_sets, \(g, nm) tibble::tibble(
  set = nm,
  n_input = length(unique(toupper(g))),
  n_in_ranking = length(cell_type_markers[[nm]]))) |> 
  print(n = Inf)

# Add to collections under "cell_type_markers"
collections[["cell_type_markers"]] <- cell_type_markers


# Check gene symbols match universe
coverage <- purrr::imap_dfr(collections, \(s, nm) {
  genes <- unlist(s)
  tibble::tibble(
    library        = nm,
    n_sets         = length(s),
    n_genes        = dplyr::n_distinct(genes),
    pct_in_ranking = round(100 * mean(unique(genes) %in% names(vec_sort)), 1)
  )
})
coverage

# 3. fgsea per library -----------------------------------------------------------
run_gsea <- function(pathways, name) {
  res <- fgsea::fgseaMultilevel(
    pathways = pathways, stats = vec_sort,
    minSize = 15, maxSize = 500,
    BPPARAM = BiocParallel::MulticoreParam(5))
  res[, library := name]
  res[order(padj)]
}

gsea_list <- purrr::imap(collections, \(sets, nm) run_gsea(sets, nm))

# 4. Collapse redundant pathways, save ---------------------------------------------
collapse_sig <- function(res, pathways, alpha = 0.05) {
  sig <- res[padj <= alpha]
  if (nrow(sig) < 2) return(sig)
  cp <- fgsea::collapsePathways(sig, pathways[sig$pathway], vec_sort)
  sig[pathway %in% cp$mainPathways]
}

gsea_sig <- purrr::imap(gsea_list, \(res, nm) collapse_sig(res, collections[[nm]])) |>
  data.table::rbindlist()
gsea_all <- data.table::rbindlist(gsea_list)

for (d in list(gsea_all, gsea_sig))
  d[, leadingEdge := vapply(leadingEdge, paste, character(1), collapse = ";")]

data.table::fwrite(gsea_all, "gsea_enrichr_all.csv")
data.table::fwrite(gsea_sig, "gsea_enrichr_significant.csv")

gsea_sig[order(NES), .(library, pathway, NES, padj, size)]

plot_es <- function(lib, pathway) {
  fgsea::plotEnrichment(collections[[lib]][[pathway]], vec_sort) +
    labs(title = pathway, subtitle = lib, x = "Rank (T2D up -> down)", y = "Enrichment score")
}


reactome_collapsed <- fgsea::collapsePathways(gsea_list[["Reactome_Pathways_2024"]], stats = vec_sort, pathways = collections[["Reactome_Pathways_2024"]])

reactome_collapsed[["parentPathways"]]

reactome_gsea_parent <- gsea_list[["Reactome_Pathways_2024"]] |> dplyr::filter(pathway %in% reactome_collapsed[["parentPathways"]])

pdf(here::here("islet_cartography_scrna/data/differential_genes_across_disease/nd_t2d_per_dataset/plots/reactome_metabolism_beta.pdf"),
    width = 3, height = 2)
# Top pathway in a library
top <- gsea_list[["Reactome_Pathways_2024"]] %>% 
  dplyr::filter(pathway == "Metabolism of Amino Acids and Derivatives")
plot_es("Reactome_Pathways_2024", top$pathway)
dev.off()


plot_nes <- function(alpha = 0.05, n = 50) {
  
  d <- reactome_gsea_parent[padj <= alpha]
  if (nrow(d) == 0) return(message("No significant pathways in ", "Reactome"))
  
  # top n per direction, ranked by padj
  d[, up := NES > 0]
  d <- d[order(padj), head(.SD, n), by = up]
  d[, pathway := stringr::str_wrap(pathway, 40)]
  
  ggplot(d, aes(NES, reorder(pathway, NES), fill = NES > 0)) +
    geom_col() +
    scale_fill_manual(values = c("TRUE" = "firebrick", "FALSE" = "steelblue"),
                      labels = c("TRUE" = "Up in T2D", "FALSE" = "Down in T2D"),
                      name = NULL) +
    labs(title = "Reactome", x = "Normalized enrichment score (NES)", y = NULL) +
    theme_classic()
}
plot_nes()

pdf(here::here("islet_cartography_scrna/data/differential_genes_across_disease/nd_t2d_per_dataset/plots/reactome_gsea_beta.pdf"),
    width = 3, height = 5)
reactome_gsea_parent |> 
  as.data.frame() |> 
  dplyr::mutate(pathway = stringr::str_wrap(pathway, 40)) |> 
  ggplot2::ggplot(aes(NES, reorder(pathway, NES), fill = NES > 0)) +
  geom_col() +
  scale_fill_manual(values = c("TRUE" = "firebrick", "FALSE" = "steelblue"),
                    labels = c("TRUE" = "Up in T2D", "FALSE" = "Down in T2D"),
                    name = NULL) +
  labs(title = "Reactome", x = "Normalized enrichment score (NES)", y = NULL) +
  my_theme()
dev.off()

sig_test <- gsea_all |> dplyr::filter(padj <= 0.05)
gsea_sig |> 
  dplyr::mutate(pathway = fct_reorder(pathway, NES, .fun = sum)) |> 
  ggplot2::ggplot(ggplot2::aes(x=library, y = pathway, fill = NES)) +
  ggplot2::geom_tile() +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5))




# Collapse (only on significant pathways)
res <- gsea_list[["Reactome_Pathways_2024"]]
res_sig <- res[res$padj < 0.0599, ]
res_sig <- res_sig[order(res_sig$pval), ]

reactome_collapsed <- fgsea::collapsePathways(
  fgseaRes = res_sig,
  pathways = collections[["Reactome_Pathways_2024"]],
  stats    = vec_sort
)

# 2. Keep the independent (main) pathways, ordered by NES
main_paths <- res |>
  dplyr::filter(pathway %in% reactome_collapsed$mainPathways) |>
  dplyr::arrange(dplyr::desc(NES)) |>
  dplyr::pull(pathway)

pdf(here::here("islet_cartography_scrna/data/differential_genes_across_disease/nd_t2d_per_dataset/plots/reactome_gsea_beta_table.pdf"),
    width = 10, height = 20)
# 3. Plot the table
plotGseaTable(
  pathways  = collections[["Reactome_Pathways_2024"]][main_paths],
  stats     = vec_sort,
  fgseaRes  = res,
  gseaParam = 0.5
)

dev.off()
# Description -------------------------------------------------------------
# OBS this script was made with CLAUDE, and inspected by me
# Adds handover information to every file listed in data_overview.csv:
#   - description : what the file contains                     (filled in by hand / CLAUDE below)
#   - size        : file size on disk                          (computed automatically)
#   - category    : preprocess / paper / exploration_unfinished / archive / handover
#                   (same categories as handover/data_overview.csv)

# Set up ------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
data_path <- here::here("islet_cartography_scrna/data")
script_path <- here::here("islet_cartography_scrna/scripts")
out_path <- here::here("islet_cartography_scrna/handover")

# Get files ---------------------------------------------------------------
all_files <- list.files(path = here::here("islet_cartography_scrna/data"), recursive = T, full.names = T)

overview <- as_tibble(x = all_files) |> 
  dplyr::transmute(root = stringr::str_remove(value, "/work/islet_cartography_scrna/data/"),
                   folder = dirname(root),
                   file_name = basename(root),
                   extensions = tools::file_ext(file_name),
                   depth = stringr::str_count(root, "/")) |> 
  dplyr::filter(!grepl("plot", folder))

# Annotations (EDIT HERE) -------------------------------------------------
# One row per group of files. `pattern` is a regular expression matched against
# the `root` column (path relative to data/).
# Rows are checked from top to bottom and the FIRST matching row wins, so put
# specific patterns (single files) ABOVE general ones (whole folders).
# Leave a field as NA if unknown. If `script` is NA, a suggestion is made
# automatically (see `script_suggested`).
# Scripts are given relative to scripts/.
#
# Rows where the script could not be confirmed are left as NA, and are marked
# with "# CHECK" if the description is uncertain.

annotations <- tibble::tribble(
  ~pattern, ~description, ~script, ~category,

  # anndata -----------------------------------------------------------------
  "^anndata/AH_combined\\.h5ad$",
  "FINAL atlas with cell type annotation (cell_type / cell_type_broad). Use this one; see handover/adata_description.md",
  "annotate/AC_add_cell_type_annotation_to_anndata.ipynb; supplementary_files/meta_data.ipynb",
  "paper",

  "^anndata/A_combined\\.h5ad$",
  "All datasets combined; read-based datasets gene-length normalized. Keep until the paper is accepted",
  "prepare_anndata/AC_normalize_by_gene_length.ipynb",
  "preprocess",

  "^anndata/AB_combined\\.h5ad$",
  "A_combined + predicted sex and revoked flag. Keep until the paper is accepted",
  "prepare_anndata/AD_determine_sex_and_clean_adata.ipynb",
  "preprocess",

  "^anndata/AC_combined\\.h5ad$",
  "AB_combined + second-pass integration embeddings. Keep until the paper is accepted",
  "integrate/AE_second_pass_integrate.ipynb",
  "preprocess",

  "^anndata/AD_combined\\.h5ad$",
  "AC_combined with only the chosen second-pass embedding kept. Keep until the paper is accepted",
  "integrate/AG_cleanup_object.ipynb",
  "preprocess",

  "^anndata/AE_combined\\.h5ad$",
  "After per-cluster QC (low-quality cells and doublets removed). Keep until the paper is accepted",
  "quality_control_per_cluster/AF_quality_control_per_cluster.ipynb",
  "preprocess",

  "^anndata/AF_combined\\.h5ad$",
  "AE_combined + third-pass latent embeddings (X_latent_*). Keep until the paper is accepted",
  "integrate/AJ_third_pass_integrate.ipynb",
  "preprocess",

  "^anndata/AG_combined\\.h5ad$",
  "AF_combined + neighbors, UMAP and leiden clusters. Keep until the paper is accepted",
  "integrate/AM_third_pass_plot_umap.ipynb; annotate/AA_prepare.ipynb",
  "preprocess",

  "^anndata/metadata/",
  "Per-dataset cell metadata used to create the per-dataset AnnData objects",
  "prepare_anndata/AA_prepare_files_for_anndata.R",
  "preprocess",

  "^anndata/preprocess/",
  "One AnnData per dataset; copies of anndata/raw/ where read-based (full-length) datasets are gene-length normalized. Input for A_combined; can be deleted (regenerated from raw/)",
  "prepare_anndata/AC_normalize_by_gene_length.ipynb",
  "preprocess",

  "^anndata/raw/",
  "One AnnData per dataset before combining. Starting point for rebuilding all combined objects; always keep",
  "prepare_anndata/AB_create_anndata_objects.ipynb",
  "preprocess",

  # annotate ----------------------------------------------------------------
  "^annotate/deseq_onevsother_broad_unique/.*_sample_meta\\.csv$",
  "Pseudobulk sample metadata for the one-vs-rest DESeq2 test of each broad cell type (duplicated donors removed)",
  "annotate/AE_marker_genes_deseq2_cell_type_broad_unique_donor.ipynb",
  "preprocess",

  "^annotate/deseq_onevsother_broad_unique/",
  "Pseudobulk DESeq2 one-vs-rest results per broad cell type per dataset. Input for marker_genes/cell_type_broad*.R",
  "annotate/AE_marker_genes_deseq2_cell_type_broad_unique_donor.ipynb",
  "preprocess",

  "^annotate/deseq_onevsother_unique_between/.*_sample_meta\\.csv$",
  "Pseudobulk sample metadata for the DESeq2 test between sub cell types within a broad cell type",
  "annotate/AF_marker_genes_deseq2_cell_type_between_unique_donor.ipynb",
  "preprocess",

  "^annotate/deseq_onevsother_unique_between/",
  "Pseudobulk DESeq2 results between sub cell types within a broad cell type, per dataset. Input for marker_genes/cell_type_between*.R",
  "annotate/AF_marker_genes_deseq2_cell_type_between_unique_donor.ipynb",
  "preprocess",

  "^annotate/files/obs\\.csv$",
  "Cell metadata (obs) of AH_combined incl. cell type annotation. Input for many downstream R scripts",
  "annotate/AC_add_cell_type_annotation_to_anndata.ipynb",
  "preprocess",

  "^annotate/files/leiden_1\\.5_clusterings_igraph\\.csv$",
  "Leiden clusters (resolution 1.5) per cell, used for manual annotation",
  "annotate/AA_prepare.ipynb",
  "preprocess",

  "^annotate/files/ucell_canonical_genes\\.csv$",
  "UCell scores of canonical marker gene sets per cell (Supp. Fig. 1F)",
  "annotate/AG_canonical_genes_score.ipynb",
  "preprocess",

  "^annotate/files/gurp_",
  "Van Gurp islet cell type gene sets downloaded from MSigDB",
  "annotate/AG_canonical_genes_score.ipynb",
  "preprocess",

  "^annotate/files/panglaodb",
  "PanglaoDB marker gene database (downloaded)",
  NA,
  "preprocess",

  # cell type prioritization / proportions -----------------------------------
  "^cell_type_prioritization/files/",
  "Augur results: which cell types change most with disease, per dataset (unfinished analysis)",
  "cell_type_prioritization/AA_augur.ipynb",
  "exploration_unfinished",

  "^cell_type_proportions/files/",
  "Cell type proportions ND vs T2D: per-dataset binomial GLM, meta-analysis, leave-one-out and fit diagnostics (Figure 1F)",
  "cell_type_proportions/cell_type_proportions.R",
  "paper",

  # differential genes across disease ----------------------------------------
  "^differential_genes_across_disease/files/",
  "Older DE ND vs T2D results (all cell types, grid search); not written by the current scripts", # CHECK
  NA,
  "exploration_unfinished",

  "^differential_genes_across_disease/nd_t2d_per_dataset/meta_forest_loo/",
  "DE ND vs T2D: leave-one-dataset-out meta-analysis per gene, per cell type",
  "differential_genes_across_disease/nd_t2d_per_dataset.R",
  "exploration_unfinished",

  "^differential_genes_across_disease/nd_t2d_per_dataset/meta_forest/",
  "DE ND vs T2D: per-dataset estimates used for forest plots, per cell type",
  "differential_genes_across_disease/nd_t2d_per_dataset.R",
  "exploration_unfinished",

  "^differential_genes_across_disease/nd_t2d_per_dataset/meta_pooled/",
  "DE ND vs T2D: pooled (random-effects) meta-analysis results per gene, per cell type",
  "differential_genes_across_disease/nd_t2d_per_dataset.R",
  "exploration_unfinished",

  "^differential_genes_across_disease/nd_t2d_per_dataset/.*_sample_meta\\.csv$",
  "Pseudobulk sample metadata for the per-dataset DESeq2 test ND vs T2D, per cell type",
  "differential_genes_across_disease/nd_t2d_per_dataset.ipynb",
  "exploration_unfinished",

  "^differential_genes_across_disease/nd_t2d_per_dataset/",
  "Pseudobulk DESeq2 results ND vs T2D per dataset, per cell type",
  "differential_genes_across_disease/nd_t2d_per_dataset.ipynb",
  "exploration_unfinished",

  # disease relevance ---------------------------------------------------------
  "^disease_relevance/files/ic_[0-9]+/",
  "scDRS disease relevance scores for one dataset (folder = ic_id_dataset): per-cell scores and group-level tests by cell type, disease and donor, per trait",
  "disease_relevance/AB_disease_scores.ipynb",
  "exploration_unfinished",

  "^disease_relevance/files/pops_weight",
  "PoPS trait gene sets in scDRS .gs format (weighted / unweighted)",
  "disease_relevance/AA_prepare_gene_sets.R",
  "exploration_unfinished",

  "^disease_relevance/files/covariates\\.tsv$",
  "Covariates used for scDRS score computation",
  "disease_relevance/AB_disease_scores.ipynb",
  "exploration_unfinished",

  "^disease_relevance/files/(NIHMS1956161|pops)",
  "PoPS supplementary tables from the publication (downloaded); input for the PoPS gene sets",
  NA,
  "exploration_unfinished",

  # figures -------------------------------------------------------------------
  "^figures/figure_1/",
  "Figure 1: PDF, one source-data CSV per panel, and a manifest mapping panel -> source data -> script",
  "figures/figure_1.R",
  "paper",

  "^figures/supplementary_figure_1/",
  "Supplementary Figure 1: PDF, one source-data CSV per panel, and a manifest mapping panel -> source data -> script",
  "figures/supplementary_figure_1.R",
  "paper",

  # handover ------------------------------------------------------------------
  "^handover/",
  "List of all files in data/ (input for this script)",
  "handover_overview/data_overview.R",
  "handover",

  # integrate -----------------------------------------------------------------
  "^integrate/files/pcr_permutation_plot\\.pdf$",
  "Plot of principal component regression of covariates (Supp. Fig. 1C)",
  "integrate/plot_pca_regression.R",
  "preprocess",

  "^integrate/files/",
  "Principal component regression of covariates with permutation test (Supp. Fig. 1C, principal_component_regression table)",
  "integrate/AA_preapre_for_integration.ipynb",
  "preprocess",

  "^integrate/first_pass/embedding/",
  "First-pass integration embeddings per tool (PCA / scVI / scPoli / sysVI) and HVG set",
  "integrate/AB_integrate_first_pass.ipynb",
  "preprocess",

  "^integrate/first_pass/files/benchmark_",
  "First-pass integration benchmark results (scIB-type metrics)",
  "integrate/AC_first_pass_benchmark.ipynb",
  "preprocess",

  "^integrate/first_pass/files/.*_colormap\\.csv$",
  "Colour palettes for metadata columns used in UMAP plots",
  "integrate/AD_first_pass_umap.ipynb",
  "preprocess",

  "^integrate/first_pass/files/hvgs_",
  "Highly variable genes (500 / 1000 / 2000) used for first-pass integration",
  "integrate/AB_integrate_first_pass.ipynb",
  "preprocess",

  "^integrate/first_pass/files/",
  "First-pass integration helper file", # CHECK (AC_combined_metadata.csv, integrate_winner.csv)
  NA,
  "preprocess",

  "^integrate/first_pass/models/",
  "First-pass trained integration models (scVI / scPoli / sysVI), one folder per model. Not used by paper outputs; keep until the paper is accepted",
  "integrate/AB_integrate_first_pass.ipynb",
  "preprocess",

  "^integrate/first_pass/objects/",
  "Combined object with all first-pass embeddings (input to integrate/AE)",
  "integrate/AC_first_pass_benchmark.ipynb",
  "preprocess",

  "^integrate/second_pass/files/",
  "Second-pass integration benchmark results (Supp. Fig. 1D, integration_benchmark table)",
  "integrate/AF_second_pass_benchmark.ipynb",
  "preprocess",

  "^integrate/second_pass/models/",
  "Second-pass VAE grid: latent embedding (latent_N.npy) and model weights (model_weights_N.pth) per model",
  "integrate/AE_second_pass_integrate.ipynb",
  "preprocess",

  "^integrate/second_pass/[^/]+$",
  "Copy of second-pass benchmark results per variable (also in second_pass/files/)", # CHECK
  "integrate/AF_second_pass_benchmark.ipynb",
  "preprocess",

  "^integrate/third_pass/files/",
  "Third-pass integration benchmark results",
  "integrate/AK_third_pass_benchmark.ipynb",
  "preprocess",

  "^integrate/third_pass/models/",
  "Third-pass VAE grid: latent embedding (latent_N.npy) and model weights (model_weights_N.pth) per model. Model 1 is behind X_latent_1; needed to reproduce it or map new data",
  "integrate/AJ_third_pass_integrate.ipynb",
  "preprocess",

  # marker genes --------------------------------------------------------------
  "^marker_genes/cell_type_between/meta_forest_loo/",
  "Sub cell type markers: leave-one-dataset-out meta-analysis per gene, per cell type",
  "marker_genes/cell_type_between.R",
  "paper",

  "^marker_genes/cell_type_between/meta_forest/",
  "Sub cell type markers: per-dataset estimates used for forest plots, per cell type",
  "marker_genes/cell_type_between.R",
  "paper",

  "^marker_genes/cell_type_between/meta_pooled/",
  "Sub cell type markers: pooled (random-effects) meta-analysis results per gene, per cell type",
  "marker_genes/cell_type_between.R",
  "paper",

  "^marker_genes/cell_type_between/robust_markers/",
  "Robust markers and top 4 markers per sub cell type (Figure 1D)",
  "marker_genes/cell_type_between_robust_markers.R",
  "paper",

  "^marker_genes/cell_type_broad/meta_forest_loo/",
  "Broad cell type markers: leave-one-dataset-out meta-analysis per gene, per cell type (Figure 1E)",
  "marker_genes/cell_type_broad.R",
  "paper",

  "^marker_genes/cell_type_broad/meta_forest/",
  "Broad cell type markers: per-dataset estimates used for forest plots, per cell type (Figure 1E)",
  "marker_genes/cell_type_broad.R",
  "paper",

  "^marker_genes/cell_type_broad/meta_pooled/",
  "Broad cell type markers: pooled (random-effects) meta-analysis results per gene, per cell type",
  "marker_genes/cell_type_broad.R",
  "paper",

  "^marker_genes/cell_type_broad/robust_markers/",
  "Robust markers and top 4 markers per broad cell type (Figure 1D)",
  "marker_genes/cell_type_broad_robust_markers.R",
  "paper",

  # metadata ------------------------------------------------------------------
  "^metadata/meta_list_1\\.qs2$",
  "Processed metadata of all datasets combined in one list",
  "meta_data/AB_combine_metadata.R",
  "preprocess",

  "^metadata/id_list\\.qs2$",
  "Islet Cartography IDs (ic_id_*) joined with STAR QC",
  "meta_data/AC_ic_id.R",
  "preprocess",

  "^metadata/study_number\\.qs2$",
  "Study number per dataset, used to build ic ids",
  "meta_data/AA_raw_metadata.R",
  "preprocess",

  "^metadata/.*_class\\.csv$",
  "Column classes of the parsed metadata for one dataset",
  "meta_data/AA_raw_metadata.R",
  "preprocess",

  "^metadata/",
  "Raw metadata of one dataset parsed into a common format",
  "meta_data/AA_raw_metadata.R",
  "preprocess",

  "^metadata_harmonized/meta_harmonized\\.(csv|qs2)$",
  "Harmonized technical and donor metadata used for integration and objects",
  "meta_data/AD_techinical_variation.R",
  "preprocess",

  "^metadata_harmonized/meta_harmonized_(medication|patch)\\.csv$",
  "Harmonized medication (HPAP / Motakis) and Patch-seq metadata",
  "meta_data/AE_extended_metadata.R",
  "preprocess",

  "^metadata_harmonized/metadata_combined_harmonized\\.csv$",
  "Harmonized metadata for all cells, used for AnnData creation",
  "prepare_anndata/AA_prepare_files_for_anndata.R",
  "preprocess",

  "^meta_data_overview/files/blood_and_bmi_statistical_test\\.csv$",
  "Tests of whether covariates (e.g. blood measures, BMI) differ by diabetes status (Figure 1B)",
  "meta_data_overview/covariate_correlation.R",
  "paper",

  "^meta_data_overview/files/",
  "Cell metadata after annotation, used for metadata overview and covariate tests",
  NA,
  "paper",

  # paper text ----------------------------------------------------------------
  "^paper_text/",
  "Methods and figure legends for the paper (docx / pdf)",
  "manual",
  "paper",

  # quality control -----------------------------------------------------------
  "^quality_control/first_pass/barcode_ranks/",
  "Barcode ranks, lower threshold and non-empty barcodes per sample (empty droplet detection)",
  "quality_control/AB_find_empty_droplets.R",
  "preprocess",

  "^quality_control/first_pass/quality_metrics_updated/",
  "Per-cell QC metrics per dataset with QC thresholds applied and excluded samples / donors marked",
  "quality_control/AF_quality_control_thresholds.R",
  "preprocess",

  "^quality_control/first_pass/quality_metrics/",
  "Per-cell QC metrics per dataset",
  "quality_control/AD_quality_control_metrics.R",
  "preprocess",

  "^quality_control/first_pass/first_pass_threshold\\.csv$",
  "QC thresholds per study / platform",
  "quality_control/AF_quality_control_thresholds.R",
  "preprocess",

  "^quality_control/mito_ribo_protein_genes\\.qs2$",
  "Lists of mitochondrial, ribosomal and protein-coding genes used for QC metrics",
  "misc/define_mito_ribo_protein_genes.R",
  "preprocess",

  "^quality_control/star_quality_raw\\.qs2$",
  "STAR alignment QC added to ic ids",
  "quality_control/AA_star_alignment_qc.R",
  "preprocess",

  "^quality_control_per_cluster/first_pass/files/(adata_obs|diff_genes_)",
  "Per-cluster QC metrics (adata_obs.csv) and DE of suspicious clusters (diff_genes_<cluster>.csv)",
  "quality_control_per_cluster/AD_export_quality_control_metrics.ipynb",
  "preprocess",

  "^quality_control_per_cluster/first_pass/files/barcodes_",
  "Barcodes that passed / failed per-cluster QC",
  "quality_control_per_cluster/AE_quality_control_plots.R",
  "preprocess",

  "^quality_control_per_cluster/first_pass/files/doublet_probabilities\\.csv$",
  "Doublet probabilities per cell (droplet data)",
  "quality_control_per_cluster/AA_predict_doublets.ipynb",
  "preprocess",

  "^quality_control_per_cluster/first_pass/files/hvgs_1000\\.txt$",
  "Highly variable genes used for doublet prediction",
  "quality_control_per_cluster/AA_predict_doublets.ipynb",
  "preprocess",

  "^quality_control_per_cluster/first_pass/files/marker_gene_scores\\.csv$",
  "Marker gene scores per cell (Azimuth gene sets)",
  "quality_control_per_cluster/AB_marker_scores.ipynb",
  "preprocess",

  "^quality_control_per_cluster/first_pass/objects/",
  "AnnData subset to highly variable genes, used for doublet prediction",
  "quality_control_per_cluster/AA_predict_doublets.ipynb",
  "preprocess",

  # scdrs ---------------------------------------------------------------------
  "^scdrs/files/",
  "List of GWAS traits with download URLs and md5 sums (input)",
  "manual",
  "exploration_unfinished",

  "^scdrs/gs_files/",
  "Trait gene sets from GWAS in scDRS .gs format (incl. Gabija T1D/T2D sets)",
  "scdrs/prepare_gene_sets.ipynb",
  "exploration_unfinished",

  "^scdrs/pval_zscore/",
  "Gene x trait MAGMA p-value and z-score matrices",
  "scdrs/prepare_gene_sets.ipynb",
  "exploration_unfinished",

  "^scdrs/reference/",
  "Downloadable reference data (dbSNP / 1000 Genomes SNP lists, MAGMA gene annotation); only needed to rerun",
  "scdrs/prepare_gene_sets.ipynb",
  "exploration_unfinished",

  "^scdrs/ref_magma/",
  "Downloadable MAGMA reference data (1000 Genomes LD panels, NCBI gene locations); only needed to rerun",
  "scdrs/prepare_gene_sets.ipynb",
  "exploration_unfinished",

  "^scdrs/sumstats_annotated/",
  "MAGMA gene-level results per trait",
  "scdrs/prepare_gene_sets.ipynb",
  "exploration_unfinished",

  # sex prediction ------------------------------------------------------------
  "^sex_predicted/files/",
  "Sex prediction from expression (results and intermediate results) and data status per barcode (Supp. Fig. 1A)",
  "prepare_anndata/AD_determine_sex_and_clean_adata.ipynb",
  "preprocess",

  # star quality --------------------------------------------------------------
  "^star_quality/",
  "STAR alignment QC per dataset",
  "download_alignment/<dataset>/alignment_qc_<dataset>.sh",
  "preprocess",

  # supplementary files -------------------------------------------------------
  "^supplementary_files/tables/",
  "Supplementary table; supplementary_table_<name>.csv is made by supplementary_files/table_<name>.R",
  "supplementary_files/table_<name>.R",
  "paper",

  "^supplementary_files/meta_data(_description)?\\.csv$",
  "Cell metadata (all obs of AH_combined) and a description of every column",
  "supplementary_files/meta_data.ipynb",
  "paper",

  "^supplementary_files/canonical_marker_genes\\.csv$",
  "Canonical marker gene sets per cell type",
  "supplementary_files/canonical_marker_genes.ipynb",
  "paper",

  "^supplementary_files/(duplicated|excluded)_donors\\.csv$",
  "Donor lists: donors present in several datasets / donors to exclude from donor-level analyses (copies of data/)",
  "annotate/AD_find_duplicated_donors_and_donors_to_exclude.R",
  "paper",

  # files directly in data/ ---------------------------------------------------
  "^(duplicated|excluded)_donors\\.csv$",
  "Original donor lists: donors present in several datasets / donors to exclude (copies in supplementary_files/)",
  "annotate/AD_find_duplicated_donors_and_donors_to_exclude.R",
  "preprocess",

  "^reference\\.txt$",
  "References for the canonical marker gene sets",
  "manual",
  "paper",

  "^[^/]+$",
  "Older helper file from an earlier version of the analysis; use supplementary_files/meta_data.csv instead",
  "older",
  "archive"
) |>
  dplyr::mutate(dplyr::across(dplyr::everything(), as.character))

# Match annotations to files ----------------------------------------------
# index of the first annotation row whose pattern matches each file
match_idx <- purrr::map_int(overview$root, \(r) {
  hit <- which(stringr::str_detect(r, annotations$pattern))
  if (length(hit) == 0) NA_integer_ else hit[1]
})

df <- overview |>
  dplyr::mutate(
    pattern = annotations$pattern[match_idx],
    description = annotations$description[match_idx],
    script = annotations$script[match_idx],
    category = annotations$category[match_idx]
  )

# Size --------------------------------------------------------------------
df <- df |>
  dplyr::mutate(
    size = trimws(as.character(fs::as_fs_bytes(as.numeric(fs::file_size(file.path(data_path, root))))))
  )

# Save --------------------------------------------------------------------
df <- df |>
  dplyr::select(
    root, folder, file_name, extensions, depth,
    category, description, size)

vroom::vroom_write(
  df,
  file.path(out_path, "data_overview.csv"),
  delim = ",",
  na = ""
)

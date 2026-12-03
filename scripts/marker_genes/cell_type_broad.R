# Description -------------------------------------------------------------
# Identify marker genes from meta analysis of cell types
# in this in terminal Rscript islet_cartography_scrna/scripts/marker_genes/cell_type_broad.R
# Setup -------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
set.seed(1000)
vik <- khroma::color("vik")

base_path <- here::here("islet_cartography_scrna/data/marker_genes")
dir.create(base_path, showWarnings = FALSE)
dir.create(paste0(base_path, "/", "cell_type_broad"), showWarnings = FALSE)
dir.create(paste0(base_path, "/", "cell_type_broad/meta_pooled"), showWarnings = FALSE)
dir.create(paste0(base_path, "/", "cell_type_broad/meta_forest"), showWarnings = FALSE)
dir.create(paste0(base_path, "/", "cell_type_broad/meta_forest_loo"), showWarnings = FALSE)
dir.create(paste0(base_path, "/", "cell_type_broad/meta_plots"), showWarnings = FALSE)
dir.create(paste0(base_path, "/", "nd_t2d_per_dataset/pooled_data"), showWarnings = FALSE)
dir.create(paste0(base_path, "/", "cell_type_broad/evidence_score"), showWarnings = FALSE)

library(furrr)
future::plan(future::multicore, workers = 60) # use multisession if running in R studio
future::nbrOfWorkers()
# In terminal: Rscript islet_cartography_scrna/scripts/marker_genes/cell_type_broad.R
# Run meta analysis -------------------------------------------------------
dir_path <- here::here("islet_cartography_scrna/data/annotate/deseq_onevsother_broad_unique")
all_files <- list.files(dir_path, pattern = "\\.csv$", full.names = TRUE)

# Meta data paths
meta_paths <- all_files |>
  purrr::keep(\(x) stringr::str_detect(x, "_sample_meta\\.csv$")) |>
  purrr::set_names(\(x) stringr::str_remove(basename(x), "_sample_meta\\.csv$"))

# Deseq2 paths
df_paths <- all_files |>
  purrr::discard(\(x) stringr::str_detect(
    basename(x),
    "_sample_meta\\.csv$|^mean_genes_expressed|^percentage_of_genes_expressed"
  )) |>
  purrr::set_names(\(x) stringr::str_remove(basename(x), "\\.csv$"))

stopifnot(identical(names(meta_paths), names(df_paths)))

# df_paths |>
#   purrr::iwalk(\(x, idx) purrr::possibly(process_and_save)(deseq_path = x,
#                                                            meta_path = meta_paths[[idx]],
#                                                            target = idx,
#                                                            analysis = "markers",
#                                                            save_path = paste0(base_path, "/", "cell_type_broad")))

# Only run specific cell types
cell_types <- c("beta", "alpha", "delta", "gamma", "epsilon")

setdiff(cell_types, names(df_paths)) 

df_paths_sub <- df_paths[names(df_paths) %in% cell_types]

# run
df_paths |>
  purrr::iwalk(\(x, idx) purrr::possibly(process_and_save, quiet = FALSE)(
    deseq_path = x,
    meta_path  = meta_paths[[idx]],
    target     = idx,
    overwrite = F,
    analysis   = "markers",
    save_path  = paste0(base_path, "/", "cell_type_broad")))


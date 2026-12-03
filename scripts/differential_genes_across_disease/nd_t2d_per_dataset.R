# Description -------------------------------------------------------------
# Identify marker genes from meta analysis of cell types
# in this in terminal Rscript path/to/script
# https://www.nature.com/articles/s41588-018-0268-8
# Setup -------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
set.seed(1000)
vik <- khroma::color("vik")

base_path <- here::here("islet_cartography_scrna/data/differential_genes_across_disease/")
dir.create(base_path, showWarnings = FALSE)
dir.create(paste0(base_path, "/", "nd_t2d_per_dataset"), showWarnings = FALSE)
dir.create(paste0(base_path, "/", "nd_t2d_per_dataset/meta_pooled"), showWarnings = FALSE)
dir.create(paste0(base_path, "/", "nd_t2d_per_dataset/plots"), showWarnings = FALSE)
dir.create(paste0(base_path, "/", "nd_t2d_per_dataset/meta_forest"), showWarnings = FALSE)
dir.create(paste0(base_path, "/", "nd_t2d_per_dataset/meta_forest_loo"), showWarnings = FALSE)
dir.create(paste0(base_path, "/", "nd_t2d_per_dataset/meta_plots"), showWarnings = FALSE)
dir.create(paste0(base_path, "/", "nd_t2d_per_dataset/evidence_score"), showWarnings = FALSE)

library(furrr)
future::plan(future::multicore, workers = 60) # use multisession if running in R studio
future::nbrOfWorkers()

# Run meta analysis -------------------------------------------------------
dir_path <- paste0(base_path, "/", "nd_t2d_per_dataset")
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


safe_process <- purrr::possibly(process_and_save, otherwise = NULL, quiet = FALSE)

df_paths |>
  purrr::iwalk(\(x, idx) safe_process(
    deseq_path = x,
    meta_path  = meta_paths[[idx]],
    target     = idx,
    analysis   = "t2d_nd",
    overwrite = T,
    save_path  = file.path(base_path, "nd_t2d_per_dataset")
  ))
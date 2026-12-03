# Description -------------------------------------------------------------
# Disclaimer: This script was drafted with CLAUDE, based on my previous scripts.
# This script was manually inspected and run by me. 
#
# Supplementary table: integration benchmark
# All scib-metrics results (unscaled) for the three integration rounds:
#   first_pass:  PCA, scVI, scPoli and sysVI with 500, 1000 and 2000 HVGs
#   second_pass: the 1000 HVG embeddings of the first pass and the first cVAE (X_latent_2)
#   third_pass:  the grid of 27 cVAE models after per-cluster quality control (re-integration)
# One row per embedding and batch variable with all metrics, and one summary row per embedding
# (mean over the four batch variables), which is the score used to select the model.
#
# The settings of the 27 cVAE models are reconstructed from the loop in
# integrate/AJ_third_pass_integrate.ipynb (cell 15): HVGs (outer loop), layers, embedding sizes
# (inner loop), with X_latent_<counter> counting from 0. 
#
# Inputs
#   data/integrate/<pass>/files/benchmark_celltype_sub_results_<batch variable>.csv
#
# Outputs (data/supplementary_files/tables/)
#   supplementary_table_integration_benchmark_per_batch_variable.csv
#
# in terminal: Rscript islet_cartography_scrna/scripts/supplementary_files/table_integration_benchmark.R

# Set up ------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
out_path <- here::here("islet_cartography_scrna/data/supplementary_files/tables")
create_directories(out_path)

integrate_path <- here::here("islet_cartography_scrna/data/integrate")
passes <- c("first_pass", "second_pass", "third_pass")

# Settings of the third pass cVAE grid (same loop order as AJ_third_pass_integrate.ipynb)
cvae_grid <- tidyr::expand_grid(
  n_hvgs = c(1000, 2000, 4000),
  layers = c("[256, 128]", "[256]", "[128]"),
  embedding_sizes = c("[4, 4, 8, 8]", "[4, 4, 8, 16]", "[4, 4, 8, 32]")
) |>
  dplyr::mutate(latent = base::paste0("X_latent_", dplyr::row_number() - 1), .before = 1)

# Settings of the second pass cVAE (AE_second_pass_integrate.ipynb)
cvae_second_pass <- tibble::tibble(
  latent = "X_latent_2", n_hvgs = 1000, layers = "[256, 128]", embedding_sizes = "[4, 4, 8, 32]"
)

# Batch variables have different names in the passes
batch_variable_labels <- c(
  cell_nuclei = "Cell or nucleus input",
  library_prep = "Library preparation",
  ic_id_study_overall = "Study",
  ic_id_study = "Study",
  ic_id_donor_overall = "Donor"
)

batch_variable_labels <- c(
  "cell_nuclei" ~ "Cell or nucleus input",
  "library_prep" ~ "Library preparation",
  "ic_id_study_overall" ~ "Study",
  "ic_id_study" ~ "Study",
  "ic_id_donor_overall" ~ "Donor"
)

# Load --------------------------------------------------------------------
results <- purrr::map(passes, \(pass) {
  base::list.files(
    file.path(integrate_path, pass, "files"),
    pattern = "benchmark_results_per_variable.csv",
    full.names = TRUE) |> 
    vroom::vroom(show_col_types = FALSE) |> 
    dplyr::select(-"...1") |> 
    dplyr::rename(batch_variable = Variable)}) |>
  purrr::set_names(passes) |> 
  purrr::list_rbind(names_to = "round") |> 
  dplyr::rename_with(snakecase::to_snake_case, tidyselect::everything())
    
# Add method and settings for each embedding ------------------------------
# Method and settings of each embedding
results <- results |>
  dplyr::mutate(
    batch_variable_label = batch_variable |> 
      dplyr::recode_values(
      "cell_nuclei" ~ "Cell or nucleus input",
      "library_prep" ~ "Library preparation",
      "ic_id_study_overall" ~ "Study",
      "ic_id_study" ~ "Study",
      "ic_id_donor_overall" ~ "Donor"
    ),
    method = dplyr::case_when(
      stringr::str_detect(latent, "^X_latent") ~ "cVAE",
      stringr::str_detect(latent, "^pca") ~ "PCA (unintegrated)",
      stringr::str_detect(latent, "^scvi") ~ "scVI",
      stringr::str_detect(latent, "^scpoli") ~ "scPoli",
      stringr::str_detect(latent, "^sysvi") ~ "sysVI"
    ),
    n_hvgs = readr::parse_number(stringr::str_extract(latent, "(?<=_)[0-9]+$"))
  )

# Add cVAE settings (the X_latent names are reused between passes, so join per pass)
cvae_settings <- dplyr::bind_rows(
  cvae_second_pass |> dplyr::mutate(round = "second_pass"),
  cvae_grid |> dplyr::mutate(round = "third_pass")
)

results <- results |>
  dplyr::left_join(cvae_settings, by = c("round", "latent"), suffix = c("", "_cvae")) |>
  dplyr::mutate(n_hvgs = dplyr::coalesce(n_hvgs_cvae, n_hvgs)) |>
  dplyr::select(-n_hvgs_cvae) |>
  dplyr::relocate(round, latent, method, n_hvgs, layers, embedding_sizes, batch_variable, batch_variable_label)

# Save --------------------------------------------------------------------
vroom::vroom_write(
  results,
  file.path(out_path, "supplementary_table_integration_benchmark_per_batch_variable.csv"),
  delim = ",",
  na = ""
)


# Description -------------------------------------------------------------
# Disclaimer: This script was drafted with CLAUDE, based on my previous scripts.
# This script has been manually inspected and run by me
#
# Supplementary table: thresholds used for quality control (first pass, per barcode)
# operator: the barcode is removed if <metric> <operator> <value>
#   - Thresholds on quality metrics: see check_thresholds() in misc/functions.R
#     (removed if value < lower or value > upper). Droplet-based datasets use nUMIs,
#     plate-based datasets use nCounts and the STAR mapping metrics.
#   - Empty droplets: see empty_droplets() and identify_empty_droplets() in misc/functions.R.
#     DropletUtils::emptyDrops() is run with lower = UMI threshold, and barcodes with FDR <= 0.001
#     are kept. Barcodes with total UMI <= lower are treated as ambient and not tested (removed).
#     The UMI threshold is found automatically by rank_barcodes() (psi_max = maximum number of
#     breakpoints tested), unless a manual threshold is given.
#     empty_droplets_n_umi_automatic / _manual is the UMI threshold that was used for each sample.
# name = NA: all droplet-based datasets, ic_id = NA: all samples in the dataset
#
# Dataset-level thresholds are read from first_pass_threshold.csv, and the automatic empty droplet
# thresholds from barcode_ranks/<study>_<ic_id>_lower_threshold.csv.
# ic_id_study and ic_id_dataset are taken from data/supplementary_files/meta_data.csv.
# Sample-specific settings are copied from quality_control/AB_find_empty_droplets.R and
# quality_control/AF_quality_control_thresholds.R - change them here if they are changed there.
# For samples with sample-specific thresholds, only the listed metrics differ; all other metrics
# use the dataset-level thresholds.
#
# Outputs (data/supplementary_files/tables/)
#   supplementary_table_quality_control_thresholds.csv
# in terminal: Rscript islet_cartography_scrna/scripts/supplementary_files/table_quality_control_thresholds.R

# Set up ------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
out_path <- here::here("islet_cartography_scrna/data/supplementary_files/tables")
create_directories(out_path)

qc_path <- here::here("islet_cartography_scrna/data/quality_control/first_pass")

# Helper functions --------------------------------------------------------
# Wide thresholds (threshold_<metric>_<lower|upper>) to the long table format
thresholds_to_long <- function(df) {
  df |>
    tidyr::pivot_longer(
      cols = tidyselect::starts_with("threshold_"),
      names_to = c("parameter", "bound"),
      names_pattern = "threshold_(.*)_(lower|upper)",
      values_to = "value"
    ) |>
    dplyr::filter(!base::is.na(value)) |>
    dplyr::mutate(
      level = "barcode",
      operator = dplyr::if_else(bound == "lower", "<", ">")
    ) |>
    dplyr::select(name, ic_id, parameter, value, level, operator)
}

# Empty droplets ----------------------------------------------------------
## Settings (from AB_find_empty_droplets.R and empty_droplets() / identify_empty_droplets()) ----
empty_droplet_settings <- tibble::tribble(
  ~name,          ~ic_id,        ~parameter,               ~value, ~level,    ~operator  ,   
  NA_character_,  NA_character_, "empty_droplets_fdr",     0.001,  "barcode", ">",           
  NA_character_,  NA_character_, "empty_droplets_psi_max", 5,      "sample",  NA_character_, 
  "Fang",         "ic_6_7_7",    "empty_droplets_psi_max", 10,     "sample",  NA_character_, 
  "Xin_Diabetes", "ic_24_9_9",   "empty_droplets_psi_max", 10,     "sample",  NA_character_
)

# Manual UMI thresholds (from AB_find_empty_droplets.R), used instead of the automatic threshold
manual_umi_thresholds <- tibble::tribble(
  ~ic_id,        ~manual_threshold,
  "ic_15_26_26", 200,
  "ic_15_27_27", 200,
  "ic_15_28_28", 100,
  "ic_22_13_13", 30,
  "ic_22_16_16", 30,
  "ic_22_9_9",   30,
  "ic_22_7_7",   30,
  "ic_22_8_8",   30,
  "ic_22_5_5",   30
)

## UMI thresholds per sample (from barcode_ranks/*_lower_threshold.csv) ----
threshold_paths <- base::list.files(
  file.path(qc_path, "barcode_ranks"),
  pattern = "_lower_threshold\\.csv$",
  full.names = TRUE
)

umi_thresholds <- purrr::map(threshold_paths, \(path) {
  file_id <- stringr::str_match(base::basename(path), "^(.*)_(ic_[0-9]+_[0-9]+_[0-9]+)_lower_threshold\\.csv$")
  thres <- vroom::vroom(path, delim = ",", show_col_types = FALSE)
  tibble::tibble(
    name = file_id[, 2],
    ic_id = file_id[, 3],
    automatic = thres$automatic[1],
    manual = if ("manual" %in% base::names(thres)) thres$manual[1] else NA_real_
  )
}) |>
  purrr::list_rbind()

# Check that the manual thresholds in the files are the same as in AB_find_empty_droplets.R
manual_check <- umi_thresholds |>
  dplyr::filter(!base::is.na(manual)) |>
  dplyr::select(ic_id, manual) |>
  dplyr::full_join(manual_umi_thresholds, by = "ic_id")
stopifnot(
  base::all(stats::complete.cases(manual_check)),
  base::all(manual_check$manual == manual_check$manual_threshold)
)

umi_thresholds <- umi_thresholds |>
  dplyr::mutate(
    parameter = dplyr::if_else(base::is.na(manual), "empty_droplets_n_umi_automatic", "empty_droplets_n_umi_manual"),
    value = dplyr::if_else(base::is.na(manual), base::round(automatic), manual),
    level = "barcode",
    operator = "<="
  ) |>
  dplyr::select(name, ic_id, parameter, value, level, operator) |>
  dplyr::arrange(name, ic_id)

# Quality metric thresholds -----------------------------------------------
## Dataset thresholds (from first_pass_threshold.csv) ----
dataset_thresholds <- vroom::vroom(
  file.path(qc_path, "first_pass_threshold.csv"),
  delim = ";",
  show_col_types = FALSE
) |>
  dplyr::mutate(ic_id = NA_character_) |>
  thresholds_to_long() |>
  dplyr::arrange(name, parameter)

## Sample-specific thresholds (from AF_quality_control_thresholds.R) ----
# ic_id_sample in AF_quality_control_thresholds.R -> ic_id:
# Gurp 5, 6 | HPAP_10x 9, 30, 13, 14 | Wang_Sander 4, 3, 16, 19
sample_thresholds <- tibble::tribble(
  ~name,         ~ic_id,        ~threshold_nUMIs_lower, ~threshold_nUMIs_upper, ~threshold_nFeatures_lower, ~threshold_nFeatures_upper, ~threshold_complexity_lower, ~threshold_complexity_upper,
  "Gurp",        "ic_7_3_5",    10000,                  90000,                  3000,                       9000,                       0.3,                         0.8,
  "Gurp",        "ic_7_3_6",    10000,                  50000,                  3000,                       8000,                       0.1,                         0.55,
  "HPAP_10x",    "ic_8_14_9",   1000,                   50000,                  1000,                       7000,                       0.4,                         1,
  "HPAP_10x",    "ic_8_36_30",  1000,                   15000,                  1000,                       7000,                       0.4,                         0.8,
  "HPAP_10x",    "ic_8_19_13",  1000,                   50000,                  1000,                       7000,                       0.3,                         0.8,
  "HPAP_10x",    "ic_8_20_14",  1000,                   50000,                  2000,                       9000,                       0.3,                         0.8,
  "Wang_Sander", "ic_22_4_4",   1000,                   10000,                  500,                        10000,                      0.4,                         0.8,
  "Wang_Sander", "ic_22_3_3",   1000,                   10000,                  500,                        10000,                      0.3,                         0.8,
  "Wang_Sander", "ic_22_16_16", 1000,                   10000,                  500,                        10000,                      0.3,                         0.8,
  "Wang_Sander", "ic_22_19_19", 1000,                   10000,                  500,                        10000,                      0.4,                         0.8
) |>
  thresholds_to_long() |>
  dplyr::arrange(name, ic_id, parameter)

# Combine -----------------------------------------------------------------
thresholds <- dplyr::bind_rows(
  empty_droplet_settings,
  umi_thresholds,
  dataset_thresholds,
  sample_thresholds
)

## Add ic_id_study and ic_id_dataset ----
# Kang is quality controlled as Kang_cell and Kang_nuclei, but is called Kang for empty droplets
ic_ids <- vroom::vroom(
  here::here("islet_cartography_scrna/data/supplementary_files/meta_data.csv"),
  col_select = c(name, ic_id_study, ic_id_dataset),
  show_col_types = FALSE
) |>
  dplyr::distinct()

ic_ids <- dplyr::bind_rows(
  ic_ids,
  ic_ids |> dplyr::filter(name == "Kang_cell") |> dplyr::mutate(name = "Kang")
)

stopifnot(
  "A dataset has more than one ic_id_dataset" = !base::any(base::duplicated(ic_ids$name)),
  "A dataset is not found in meta_data.csv" = base::all(stats::na.omit(thresholds$name) %in% ic_ids$name)
)

thresholds <- thresholds |>
  dplyr::left_join(ic_ids, by = "name") |>
  dplyr::relocate(ic_id_study, ic_id_dataset, .after = name)

print(thresholds, n = Inf)

# Save --------------------------------------------------------------------
vroom::vroom_write(
  thresholds,
  file.path(out_path, "supplementary_table_quality_control_thresholds.csv"),
  delim = ",",
  na = ""
)

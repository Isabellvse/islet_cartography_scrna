# Description -------------------------------------------------------------
# Disclaimer: This script was drafted with CLAUDE, based on my previous scripts.
# This script was run inspected and manually run by me. 
#
# Supplementary table: cell type annotation
# Two parts, saved as two csv files:
#   1. Clusters: each Leiden cluster / subcluster (resolution 1.5) and the broad and
#      fine-grained cell type it was annotated as, with the number of cells, donors and datasets.
#      Each cluster must map to one cell type, this is checked.
#   2. Number of cells per cell type, per dataset and disease group (long format),
#      with the percentage of cells within each dataset.
#
# All cells in the atlas are counted, also revoked cells (they are part of the atlas).
#
# Inputs
#   data/supplementary_files/meta_data.csv
#
# Outputs (data/supplementary_files/tables/)
#   supplementary_table_cell_type_annotation_clusters.csv
#   supplementary_table_cell_type_annotation_number_of_cells.csv
#
# in terminal: Rscript islet_cartography_scrna/scripts/supplementary_files/table_cell_type_annotation.R

# Set up ------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
out_path <- here::here("islet_cartography_scrna/data/supplementary_files/tables")
create_directories(out_path)

# Load --------------------------------------------------------------------
# Load per cell meta data
meta <- vroom::vroom(
  here::here("islet_cartography_scrna/data/supplementary_files/meta_data.csv"),
  col_select = c(`leiden_1.5`, `leiden_1.5_subcluster`, cell_type_broad, cell_type,
                 ic_id_dataset, ic_id_donor_overall, disease_hba1c, cell_nuclei, data_status),
  col_types = vroom::cols(`leiden_1.5` = vroom::col_character(), `leiden_1.5_subcluster` = vroom::col_character(), .default = vroom::col_guess()),
  show_col_types = FALSE
)

# 1. Clusters -------------------------------------------------------------
clusters <- meta |>
  dplyr::group_by(`leiden_1.5`, `leiden_1.5_subcluster`, cell_type_broad, cell_type) |>
  dplyr::summarise(
    n_cells = dplyr::n(),
    n_donors = dplyr::n_distinct(ic_id_donor_overall),
    n_datasets = dplyr::n_distinct(ic_id_dataset),
    fraction_nuclei = base::mean(cell_nuclei == "nuclei"),
    .groups = "drop"
  ) |>
  dplyr::rename(leiden_cluster = `leiden_1.5`, leiden_subcluster = `leiden_1.5_subcluster`) |>
  dplyr::arrange(cell_type_broad, cell_type, readr::parse_number(leiden_cluster), leiden_subcluster)

# Each subcluster should map to exactly one cell type
stopifnot(
  "Subclusters do not map to just one cell type" = clusters |> dplyr::count(leiden_subcluster) |> dplyr::pull(n) |> base::max() == 1,
  "Number of counted cells do not match with number of cell in the meta data" =  base::sum(clusters$n_cells) == base::nrow(meta)
)

# Each fine cell type should belong to one broad cell type
stopifnot(
  "Fine grained cell type belong to more than one broad cell type" = meta |> dplyr::distinct(cell_type, cell_type_broad) |> dplyr::count(cell_type) |> dplyr::pull(n) |> base::max() == 1
)

print(glue::glue(
  "{nrow(clusters)} clusters / subclusters, ",
  "{dplyr::n_distinct(clusters$cell_type_broad)} broad and ",
  "{dplyr::n_distinct(clusters$cell_type)} fine-grained cell types"
))

# 2. Number of cells ------------------------------------------------------
number_of_cells <- meta |>
  dplyr::count(ic_id_dataset, disease_hba1c, cell_type_broad, cell_type, name = "n_cells") |>
  tidyr::complete(
    tidyr::nesting(ic_id_dataset, disease_hba1c),
    tidyr::nesting(cell_type_broad, cell_type),
    fill = list(n_cells = 0L)
  ) |>
  dplyr::group_by(ic_id_dataset, disease_hba1c) |>
  dplyr::mutate(percent_of_dataset_disease = 100 * n_cells / base::sum(n_cells)) |>
  dplyr::ungroup() |>
  dplyr::arrange(readr::parse_number(ic_id_dataset), disease_hba1c, cell_type_broad, cell_type)

# Totals per cell type, for a quick overview
print(
  number_of_cells |>
    dplyr::group_by(cell_type_broad, cell_type) |>
    dplyr::summarise(n_cells = base::sum(n_cells), .groups = "drop") |>
    dplyr::mutate(percent = 100 * n_cells / base::sum(n_cells)),
  n = Inf
)

stopifnot("Number of counted cells do not match with number of cell in the meta data" = base::sum(number_of_cells$n_cells) == base::nrow(meta))

# Save --------------------------------------------------------------------
vroom::vroom_write(
  clusters,
  file.path(out_path, "supplementary_table_cell_type_annotation_clusters.csv"),
  delim = ","
)

vroom::vroom_write(
  number_of_cells,
  file.path(out_path, "supplementary_table_cell_type_annotation_number_of_cells.csv"),
  delim = ","
)

# Description -------------------------------------------------------------
# Disclaimer: This script was drafted with CLAUDE, based on my previous scripts.
# This has been inspected and run manually by me, adding comments and changes where needed. 
#
# Supplementary table: agreement with the cell type labels of the original studies
# Of the cells labelled X in the atlas, the fraction labelled Y by the original study
# (harmonized study labels), for the broad and the fine-grained annotation, across all datasets
# and per dataset. Cells labelled "unknown" or "excluded" by the study are removed,
# as in annotate/AH_annotation_agreement.R.
#
# Inputs
#   data/supplementary_files/meta_data.csv
#
# Outputs (data/supplementary_files/tables/)
#   supplementary_table_annotation_agreement.csv
#
# in terminal: Rscript islet_cartography_scrna/scripts/supplementary_files/table_annotation_agreement.R

# Set up ------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
out_path <- here::here("islet_cartography_scrna/data/supplementary_files/tables")
create_directories(out_path)

# Load --------------------------------------------------------------------
# Per cell meta data
meta <- vroom::vroom(
  here::here("islet_cartography_scrna/data/supplementary_files/meta_data.csv"),
  col_select = c(ic_id_dataset, cell_type_broad, cell_type, study_cell_annotation_harmonized),
  show_col_types = FALSE
)

# Remove cells without a study label
meta_flt <- meta |>
  dplyr::filter(!study_cell_annotation_harmonized %in% c("unknown", "excluded"))

print(glue::glue(
  "{nrow(meta) - nrow(meta_flt)} of {nrow(meta)} cells have no study label ",
  "({round(100 * (nrow(meta) - nrow(meta_flt)) / nrow(meta), 1)} %)"
))

# Helper function ---------------------------------------------------------
# Fraction of each study label within each atlas label
#' Calculate Fraction of each study label within each atlas label (total or per dataset)
#'
#' @param df dataframe of meta data 
#' @param atlas_col a character string specifying column name of the atlas labels
#' @param by_dataset a character string specifying if calculation should be done by dataset
#'
#' @returns A dataframe
agreement <- function(df, atlas_col, by_dataset = FALSE) {
  group_cols <- if (by_dataset) c("ic_id_dataset", atlas_col) else atlas_col

  df |>
    dplyr::count(dplyr::across(tidyselect::all_of(c(group_cols, "study_cell_annotation_harmonized"))), name = "n_cells") |>
    dplyr::group_by(dplyr::across(tidyselect::all_of(group_cols))) |> # group by atlas label
    dplyr::mutate(
      n_cells_atlas_label = base::sum(n_cells),
      fraction = n_cells / n_cells_atlas_label
    ) |>
    dplyr::ungroup() |>
    dplyr::rename(atlas_label = tidyselect::all_of(atlas_col),
                  study_label = study_cell_annotation_harmonized) |>
    dplyr::mutate(
      annotation_level = dplyr::if_else(atlas_col == "cell_type_broad", "broad", "fine"),
      dataset = if (by_dataset) ic_id_dataset else "all",
      .before = 1
    ) |>
    dplyr::select(-tidyselect::any_of("ic_id_dataset"))
}

# Agreement ---------------------------------------------------------------
table_out <- dplyr::bind_rows(
  agreement(meta_flt, "cell_type_broad", by_dataset = FALSE),
  agreement(meta_flt, "cell_type", by_dataset = FALSE),
  agreement(meta_flt, "cell_type_broad", by_dataset = TRUE),
  agreement(meta_flt, "cell_type", by_dataset = TRUE)
) |>
  dplyr::arrange(annotation_level, dataset != "all", readr::parse_number(dplyr::na_if(dataset, "all")), atlas_label, dplyr::desc(fraction))

# Checks ------------------------------------------------------------------
# Fractions sum to 1 within each atlas label
check <- table_out |>
  dplyr::group_by(annotation_level, dataset, atlas_label) |>
  dplyr::summarise(total = base::sum(fraction), .groups = "drop")
stopifnot("Not all fractions sum to 1!" = base::all(base::abs(check$total - 1) < 1e-9))

# Most common study label per atlas label (all datasets)
print(
  table_out |>
    dplyr::filter(dataset == "all") |>
    dplyr::group_by(annotation_level, atlas_label) |>
    dplyr::slice_max(fraction, n = 1) |>
    dplyr::ungroup(),
  n = Inf
)

# Save --------------------------------------------------------------------
vroom::vroom_write(
  table_out,
  file.path(out_path, "supplementary_table_annotation_agreement.csv"),
  delim = ","
)

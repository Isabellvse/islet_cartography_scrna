# Description -------------------------------------------------------------
# Disclaimer: This script was drafted with CLAUDE, based on my previous scripts.
# This script was manually inspected and run by me
#
# Supplementary table: overview of datasets
# One row per dataset (ic_id_dataset), with study information, library preparation
# and the number of donors and cells in the final atlas.
# The author names and accession numbers in Table S1 of the manuscript are added by hand,
# this table adds the technical columns and the counts that are derived from the data.
#
# Donors per disease group are counted from cells that are not revoked, as in the
# donor-level analyses. All cells (also revoked) are counted in n_cells.
#
# Inputs
#   data/supplementary_files/meta_data.csv   (per cell metadata of the final atlas)
#
# Outputs (data/supplementary_files/tables/)
#   supplementary_table_datasets_overview.csv
#
# in terminal: Rscript islet_cartography_scrna/scripts/supplementary_files/table_datasets_overview.R

# Set up ------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
out_path <- here::here("islet_cartography_scrna/data/supplementary_files/tables")
create_directories(out_path)

# Load --------------------------------------------------------------------
meta <- vroom::vroom(
  here::here("islet_cartography_scrna/data/supplementary_files/meta_data.csv"),
  col_select = c(
    ic_id_dataset, ic_id_study, name, pmid, doi, identifier, bioproject, 
    library_prep, platform, cell_nuclei, strandedness, count_quantification, count_molecule,
    rna_count, ic_id_donor_overall, disease_hba1c, data_status, 
  ),
  show_col_types = FALSE
)

# Helper function ---------------------------------------------------------
# Collapse the unique values of a column into one string, e.g. "cell; nuclei"
collapse_unique <- function(x) {
  base::paste(base::sort(base::unique(stats::na.omit(base::as.character(x)))), collapse = "; ")
}

# Dataset information -----------------------------------------------------
dataset_info <- meta |>
  dplyr::group_by(ic_id_dataset) |>
  dplyr::summarise(
    dplyr::across(
      c(ic_id_study, name, pmid, doi, identifier, bioproject, 
        library_prep, platform, cell_nuclei, strandedness, count_quantification,
        count_molecule, rna_count),
      collapse_unique
    ),
    n_donors = dplyr::n_distinct(ic_id_donor_overall),
    n_cells = dplyr::n(),
    n_cells_cell = base::sum(cell_nuclei == "cell"),
    n_cells_nuclei = base::sum(cell_nuclei == "nuclei"),
    n_cells_revoked = base::sum(data_status == "revoked"),
    .groups = "drop"
  )

# Donors per disease group ------------------------------------------------
donors_disease <- meta |>
  dplyr::filter(data_status == "not_revoked") |>
  dplyr::distinct(ic_id_dataset, ic_id_donor_overall, disease_hba1c)

# Each donor must have one disease status within a dataset
stopifnot(
  donors_disease |>
    dplyr::count(ic_id_dataset, ic_id_donor_overall) |>
    dplyr::pull(n) |>
    base::max() == 1
)

donors_disease_wide <- donors_disease |>
  dplyr::count(ic_id_dataset, disease_hba1c) |>
  tidyr::pivot_wider(
    names_from = disease_hba1c,
    values_from = n,
    values_fill = 0,
    names_prefix = "n_donors_"
  )

# Combine -----------------------------------------------------------------
table_out <- dataset_info |>
  dplyr::left_join(donors_disease_wide, by = "ic_id_dataset") |>
  dplyr::relocate(tidyselect::starts_with("n_donors_"), .after = n_donors) |>
  dplyr::arrange(readr::parse_number(ic_id_dataset))

# Checks
stopifnot(
  "Number of datasets do not match the source" = base::nrow(table_out) == dplyr::n_distinct(meta$ic_id_dataset),
  "Number of cells do not match the source" = base::sum(table_out$n_cells) == base::nrow(meta)
)

print(glue::glue("{nrow(table_out)} datasets, {sum(table_out$n_cells)} cells"))

# Save --------------------------------------------------------------------
vroom::vroom_write(
  table_out,
  file.path(out_path, "supplementary_table_datasets_overview.csv"),
  delim = ","
)

# Description -------------------------------------------------------------
# Disclaimer: This script was drafted with CLAUDE, based on my previous scripts.
# This script was manually inspected and run by me 
#
# Supplementary table: metadata harmonization dictionary
# For each categorical donor variable, every original label (as reported by the study)
# and the harmonized value it was recoded to.
#
# Inputs
#   data/metadata_harmonized/metadata_combined_harmonized.csv   (per cell, before quality control)
#
# Outputs (data/supplementary_files/tables/)
#   supplementary_table_metadata_harmonization_dictionary.csv
#
# in terminal: Rscript islet_cartography_scrna/scripts/supplementary_files/table_metadata_harmonization_dictionary.R

# Set up ------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
out_path <- here::here("islet_cartography_scrna/data/supplementary_files/tables")
create_directories(out_path)

# Load --------------------------------------------------------------------
meta <- vroom::vroom(
  here::here("islet_cartography_scrna/data/supplementary_files/meta_data.csv"),
  show_col_types = FALSE
)


# Build dictionary for one variable
# original:  column with the label from the study
# harmonized: named vector, names = level (broad / sub), values = harmonized column
make_dictionary <- function(df, variable, original, harmonized) {
  df |>
    # one row per donor, so donors are not counted once per cell
    dplyr::select(tidyselect::all_of(c(original, base::unname(harmonized)))) |>
    dplyr::distinct() |>
    dplyr::rename(tidyselect::all_of(c(original_label = original, harmonized))) |>
    dplyr::group_by(original_label, dplyr::across(tidyselect::all_of(base::names(harmonized)))) |>
    dplyr::ungroup() |> 
    dplyr::mutate(variable = variable, .before = 1)
}

# Build dictionaries ------------------------------------------------------
dictionary <- dplyr::bind_rows(
  make_dictionary(meta, "disease", "disease",
                  c(harmonized = "disease_harmonized")),
  make_dictionary(meta, "ethnicity", "ethnicity",
                  c(harmonized_broad = "ethnicity_broad_harmonized",
                    harmonized_sub = "ethnicity_sub_harmonized")),
  make_dictionary(meta, "cause_of_death", "cause_of_death",
                  c(harmonized_broad = "cause_of_death_broad_harmonized",
                    harmonized_sub = "cause_of_death_sub_harmonized")),
  make_dictionary(meta, "study_cell_annotation", "study_cell_annotation",
                  c(harmonized = "study_cell_annotation_harmonized"))
) |>
  dplyr::relocate(harmonized_broad, harmonized_sub, .after = harmonized) |>
  # Not reported in the study at all
  dplyr::filter(!base::is.na(original_label)) |>
  dplyr::arrange(variable, harmonized, harmonized_broad, original_label)

# Add sex
dictionary <- dictionary |> 
  dplyr::bind_rows(tibble(
  variable         = "sex;gender",
  original_label   = c("Female", "female", "Male", "male"),
  harmonized       = c("f", "f", "m", "m"),
  harmonized_broad = NA_character_,
  harmonized_sub   = NA_character_
))

# Save --------------------------------------------------------------------
vroom::vroom_write(
  dictionary,
  file.path(out_path, "supplementary_table_metadata_harmonization_dictionary.csv"),
  delim = ",",
  na = ""
)

# Description -------------------------------------------------------------
# Find duplicated donors across datasets, prioritize keeping those made with 10x,
# or those with most cell (if none has been used for 10x)

# Set up ------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
set.seed(1000)

# Load --------------------------------------------------------------------
meta <- vroom::vroom(here::here("islet_cartography_scrna/data/annotate/files/obs.csv"))

# Find duplicated donors --------------------------------------------------
# to be used for cell level analysis, where no donor-wise analysis is made
# so for example marker genes between cell types
meta |> 
  dplyr::mutate(
    library_prep_clean = dplyr::if_else(grepl("10x", library_prep, ignore.case = TRUE), "10x", "non-10x"),
    # Generally favor 10x, but not is it has been revoked
    priority = dplyr::case_when(
      library_prep_clean == "10x"     & data_status == "not_revoked" ~ 1,
      library_prep_clean == "non-10x" & data_status == "not_revoked" ~ 2,
      .default = 3)) |> 
  dplyr::group_by(ic_id_donor_overall, ic_id_dataset, priority, library_prep_clean) |> 
  dplyr::tally() |> 
  dplyr::group_by(ic_id_donor_overall) |> 
  dplyr::filter(dplyr::n_distinct(ic_id_dataset) > 1) |> 
  dplyr::arrange(ic_id_donor_overall, priority, dplyr::desc(n)) |> 
  dplyr::slice(-1) |> # remove the "best" donors
  dplyr::ungroup() |> 
  dplyr::select(ic_id_donor_overall, ic_id_dataset) |> 
  vroom::vroom_write(here::here("islet_cartography_scrna/data/duplicated_donors.csv"))

# Find donors to exclude --------------------------------------------------
# same principle as above, but here we remove donors that have been revoked 
# this is to be used for donor level analysis
meta |>
  dplyr::mutate(
    library_prep_clean = dplyr::if_else(grepl("10x", library_prep, ignore.case = TRUE), "10x", "non-10x"),
    priority = dplyr::case_when(
      library_prep_clean == "10x"     & data_status == "not_revoked" ~ 1,
      library_prep_clean == "non-10x" & data_status == "not_revoked" ~ 2,
      .default = 3) # revoked
  ) |>
  # one row per donor/dataset
  dplyr::group_by(ic_id_donor_overall, ic_id_dataset) |>
  dplyr::summarise(priority = min(priority), n = dplyr::n(), .groups = "drop") |>
  # rank datasets within each donor
  dplyr::group_by(ic_id_donor_overall) |>
  dplyr::arrange(priority, dplyr::desc(n), .by_group = TRUE) |>
  dplyr::mutate(rank = dplyr::row_number()) |>
  dplyr::ungroup() |>
  # remove: not the best dataset for the donor, OR revoked
  dplyr::filter(rank > 1 | priority == 3) |>
  dplyr::select(ic_id_donor_overall, ic_id_dataset) |> 
  vroom::vroom_write(here::here("islet_cartography_scrna/data/excluded_donors.csv"))

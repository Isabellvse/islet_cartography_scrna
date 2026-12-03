# Description -------------------------------------------------------------
# Check if covariates correlate with diabetes status
# Set up ------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
set.seed(1000)

# Load --------------------------------------------------------------------
meta <- vroom::vroom(here::here("islet_cartography_scrna/data/meta_data_overview/files/meta_data_after_annotate.csv")) 

# Statistical analysis ----------------------------------------------------
df <- meta |> 
  dplyr::select(ic_id_donor_overall, bmi, hba_1_c_percent, age_years, disease_hba1c) |> 
  dplyr::distinct() |> 
  dplyr::mutate(disease_hba1c = factor(disease_hba1c, levels = c("nd", "pre", "t2d")))

# significant differeneces? -----------------------------------------------
df |> 
  tidyr::pivot_longer(tidyselect::where(is.numeric)) |> 
  tidyr::nest(.by = "name") |> 
  dplyr::mutate(overall = purrr::map(data, \(df){
    df |> 
      rstatix::kruskal_test(value ~ disease_hba1c) |> 
      dplyr::left_join(df |> 
                         rstatix::kruskal_effsize(value ~ disease_hba1c) |> 
                         dplyr::select(-method)) |> 
      dplyr::select(-".y.")
  }),
  pairwise = purrr::map(data, \(df){
    df |> 
      rstatix::wilcox_test(value ~ disease_hba1c) |> 
      dplyr::mutate(method = "wilcox") |> 
      dplyr::left_join(df |> 
                         rstatix::wilcox_effsize(value ~ disease_hba1c)) |> 
      dplyr::select(-".y.")
  })) |> 
  dplyr::select(-data) |> 
  tidyr::pivot_longer(c(overall, pairwise), names_to = "test_type", values_to = "result") |> 
  tidyr::unnest(result) |> 
  vroom::vroom_write(here::here("islet_cartography_scrna/data/meta_data_overview/files/blood_and_bmi_statistical_test.csv"))


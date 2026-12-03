# Description -------------------------------------------------------------
# Disclaimer: This script was drafted with CLAUDE, based on my previous scripts.
# This script was manually inspected and run by me. 
#
# Supplementary table: thresholds used for quality control per cluster
#
# Outputs (data/supplementary_files/tables/)
#   supplementary_table_quality_control_per_cluster_thresholds.csv
# in terminal: Rscript islet_cartography_scrna/scripts/supplementary_files/table_quality_control_per_cluster.R

# Set up ------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
out_path <- here::here("islet_cartography_scrna/data/supplementary_files/tables")
create_directories(out_path)

# Thresholds --------------------------------------------------------------
# Thresholds (from AE_quality_control_plots.R)
cluster_doublet_probability <- 0.4 # median per cluster, >=
cluster_n_umi <- 2000              # median per cluster, <=
cluster_contrast_fraction <- 0.4   # median per cluster, <=
cluster_complexity <- 0.1          # median per cluster, <=
cell_doublet_probability <- 0.9    # per cell, >=

thresholds <- tribble(
  ~parameter,                       ~value, ~level,    ~operator, ~statistic,
  "cluster_doublet_probability",    0.4,    "cluster", ">=",      "median",
  "cluster_n_umi",                  2000,   "cluster", "<=",      "median",
  "cluster_contrast_fraction",      0.4,    "cluster", "<=",      "median",
  "cluster_complexity",             0.1,    "cluster", "<=",      "median",
  "cell_doublet_probability",       0.9,    "cell",    ">=",      NA_character_
)

# Save --------------------------------------------------------------------
vroom::vroom_write(
  thresholds,
  file.path(out_path, "supplementary_table_quality_control_per_cluster_thresholds.csv"),
  delim = ",",
  na = ""
)

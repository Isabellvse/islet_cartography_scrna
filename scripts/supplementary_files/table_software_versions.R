# Description -------------------------------------------------------------
# Disclaimer: This script was drafted with CLAUDE, based on my previous scripts.
# This script was manually inspected and run by me. 
#
# Supplementary table: software versions
# Reads the installed versions directly from the conda environments (conda-meta/*.json and
# pip *.dist-info folders) and from the R library, so the table matches what is installed.
# Two parts, saved as two csv files:
#   1. Key software: the packages named in the methods, per environment.
#   2. All packages: every package in every environment (for the code availability / reproducibility).
#
# Note: this shows what is installed now. If a package was updated after an analysis was run,
# the version used for that analysis may differ - check the versions recorded in the notebooks.
# The environment used for each analysis step is written in env_used_for (please check it).
#
# Inputs
#   <environment>/conda-meta/*.json
#   <environment>/lib/python*/site-packages/*.dist-info
#   r_library/<package>/DESCRIPTION
#
# Outputs (data/supplementary_files/tables/)
#   supplementary_table_software_versions.csv
#   supplementary_table_software_versions_all_packages.csv
#
# in terminal: Rscript islet_cartography_scrna/scripts/supplementary_files/table_software_versions.R

# Set up ------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
out_path <- here::here("islet_cartography_scrna/data/supplementary_files/tables")
create_directories(out_path)

project_path <- here::here("islet_cartography_scrna")

# Environments and what they were used for (please check)
environments <- tibble::tribble(
  ~environment,                       ~env_used_for,
  "scrna_cartography",                "Alignment (STARsolo)",
  "scrna_cartography_clone",          "Alignment (STARsolo)",
  "scrna_cartography_py_analysis",    "Preprocessing, PCR, scVI, sysVI, cVAE, doublets, clustering, benchmark (first and second pass)",
  "scrna_cartography_py_benchmark",   "Benchmark (third pass)",
  "scrna_cartography_scpoli",         "scPoli",
  "scrna_cartography_deseq",          "Sex prediction, annotation, UCell, pseudobulk, PyDESeq2, dreampy",
)

# Key python / command line software (names as in conda / pip, lower case)
key_python <- c(
  "python", "star", "scanpy", "anndata", "numpy", "pandas", "scipy", "scikit-learn",
  "torch", "pytorch", "scvi-tools", "scarches", "scib", "scib-metrics", "igraph",
  "python-igraph", "leidenalg", "umap-learn", "pydeseq2", "dreampy", "pyucell"
)

# Key R packages
key_r <- c(
  "here", "tidyverse", "dplyr", "tidyr", "purrr", "vroom", "ggplot2", "DropletUtils",
  "segmented", "edgeR", "meta", "metafor", "glmmTMB", "emmeans", "rhdf5", "qs2"
)

# Helper functions --------------------------------------------------------
# Conda packages: name and version from conda-meta/*.json
read_conda <- function(env_path) {
  paths <- base::list.files(file.path(env_path, "conda-meta"), pattern = "\\.json$", full.names = TRUE)
  purrr::map(paths, \(p) {
    j <- jsonlite::fromJSON(p, simplifyVector = FALSE)
    tibble::tibble(package = j$name, version = j$version, source = "conda")
  }) |>
    purrr::list_rbind()
}

# Pip packages: name and version from the *.dist-info folder names
read_pip <- function(env_path) {
  site_packages <- base::Sys.glob(file.path(env_path, "lib", "python*", "site-packages"))
  dist_info <- base::unlist(purrr::map(site_packages, \(s) base::list.files(s, pattern = "\\.dist-info$")))
  parts <- stringr::str_match(dist_info, "^(.*)-([^-]+)\\.dist-info$")
  tibble::tibble(package = parts[, 2], version = parts[, 3], source = "pip") |>
    dplyr::filter(!base::is.na(package))
}

# Python environments -----------------------------------------------------
python_packages <- purrr::map(environments$environment, \(env) {
  env_path <- file.path(project_path, env)
  if (!base::dir.exists(env_path)) {
    warning(glue::glue("Environment not found: {env}"))
    return(NULL)
  }
  dplyr::bind_rows(read_conda(env_path), read_pip(env_path)) |>
    dplyr::mutate(environment = env, .before = 1)
}) |>
  purrr::list_rbind() |>
  # Same naming for conda and pip (e.g. scvi_tools -> scvi-tools)
  dplyr::mutate(package = stringr::str_to_lower(stringr::str_replace_all(package, "_", "-"))) |>
  dplyr::distinct()

# R library ---------------------------------------------------------------
r_lib <- file.path(project_path, "r_library")
r_packages <- base::list.dirs(r_lib, full.names = FALSE, recursive = FALSE)
r_packages <- r_packages[base::file.exists(file.path(r_lib, r_packages, "DESCRIPTION"))]

r_versions <- purrr::map(r_packages, \(pkg) {
  d <- utils::packageDescription(pkg, lib.loc = r_lib, fields = c("Version", "Built"))
  tibble::tibble(
    environment = "r_library",
    package = pkg,
    version = d$Version,
    source = base::as.character(glue::glue("R library (built: {d$Built})"))
  )
}) |>
  purrr::list_rbind() |>
  dplyr::bind_rows(tibble::tibble(
    environment = "r_library",
    package = "R",
    version = base::paste(R.version$major, R.version$minor, sep = "."),
    source = "R used to run this script"
  ))

# Combine -----------------------------------------------------------------
all_packages <- dplyr::bind_rows(python_packages, r_versions) |>
  dplyr::left_join(environments, by = "environment") |>
  dplyr::arrange(environment, package)

key_software <- all_packages |>
  dplyr::filter(
    (environment != "r_library" & package %in% key_python) |
      (environment == "r_library" & package %in% c(key_r, "R"))
  ) |>
  dplyr::arrange(package, environment)

# Packages installed with more than one version in the same environment (check which was used)
multiple_versions <- key_software |>
  dplyr::group_by(environment, package) |>
  dplyr::filter(dplyr::n_distinct(version) > 1) |>
  dplyr::ungroup()

if (base::nrow(multiple_versions) > 0) {
  print("Packages with more than one version in the same environment:")
  print(multiple_versions, n = Inf)
}

print(key_software, n = Inf, width = Inf)

# Save --------------------------------------------------------------------
vroom::vroom_write(
  key_software,
  file.path(out_path, "supplementary_table_software_versions.csv"),
  delim = ","
)

vroom::vroom_write(
  all_packages,
  file.path(out_path, "supplementary_table_software_versions_all_packages.csv"),
  delim = ","
)

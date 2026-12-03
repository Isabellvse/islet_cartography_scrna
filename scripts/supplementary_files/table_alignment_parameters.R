# Description -------------------------------------------------------------
# Disclaimer: This script was drafted with CLAUDE, based on my previous scripts.
# This has been inspected and run manually by me, adding comments and changes where needed. 
#
# Supplementary table: STARsolo parameters per dataset
# The STAR commands are read directly from the alignment scripts
# (scripts/download_alignment/<study>/process_<study>.sh), so the table always matches the code.
# One row per STAR command. Some studies have more than one command (e.g. HPAP_10x and Motakis,
# with one command for 10x v2 and one for 10x v3 chemistry).
#
# Shell variables used for the barcode whitelists (e.g. $whitelist) are replaced by the file
# name they point to. Parameters that only relate to the computer (threads, genome loading,
# input files) are removed.
#
# Inputs
#   scripts/download_alignment/*/process_*.sh
#
# Outputs (data/supplementary_files/tables/)
#   supplementary_table_alignment_parameters.csv
#
# in terminal: Rscript islet_cartography_scrna/scripts/supplementary_files/table_alignment_parameters.R

# Set up ------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
out_path <- here::here("islet_cartography_scrna/data/supplementary_files/tables")
create_directories(out_path)

# Parameters not relevant for the results
drop_parameters <- c(
  "genomeDir", "genomeLoad", "readFilesIn", "readFilesCommand",
  "readFilesManifest", "runThreadN"
)

# Load --------------------------------------------------------------------
paths <- base::list.files(
  here::here("islet_cartography_scrna/scripts/download_alignment"),
  pattern = "^process_.*\\.sh$",
  recursive = TRUE,
  full.names = TRUE
)

# Do not use jupyter checkpoints
paths <- paths[!stringr::str_detect(paths, "ipynb_checkpoints")]
base::names(paths) <- base::basename(base::dirname(paths))

# Helper functions --------------------------------------------------------
# Read a shell script and join lines that are continued with a backslash
read_script <- function(path) {
  base::readLines(path, warn = FALSE) |>
    base::paste(collapse = "\n") |>
    stringr::str_replace_all("\\\\\\s*\\n", " ") |> # replace backslashes \\\\, replace whitespace \\s* and new line character \\n
    stringr::str_split("\n") |>
    purrr::pluck(1)
}

# Get variables assigned in the script, e.g. whitelist="/path/737K-august-2016.txt"
get_variables <- function(lines) {
  assignments <- stringr::str_match(lines, "^\\s*([A-Za-z_][A-Za-z0-9_]*)=\"?([^\"]*)\"?\\s*$")
  assignments <- assignments[!base::is.na(assignments[, 1]), , drop = FALSE]
  stats::setNames(assignments[, 3], assignments[, 2])
}

# Split a STAR command into parameter / value pairs
parse_star <- function(command, variables) {
  # Get commands, and turn into a list
  tokens <- command |>
    stringr::str_remove_all("\"") |>
    stringr::str_squish() |> # removes whitespace at the start and end
    stringr::str_split(" ") |>
    purrr::pluck(1)

  is_key <- stringr::str_detect(tokens, "^--") # detect command with "--"
  key_id <- base::cumsum(is_key) # return cumulative sum, so TRUE is 1, TRUE FALSE is 1 1, TRUE TRUE is 1 2
  # then the key_id (argument name), is grouped together with the key (argument key)

  tibble::tibble(token = tokens, key_id = key_id, is_key = is_key) |>
    dplyr::filter(key_id > 0) |> # remove STAR
    dplyr::group_by(key_id) |>
    dplyr::summarise(
      parameter = stringr::str_remove(token[is_key], "^--"),
      value = base::paste(token[!is_key], collapse = " ")
    ) |>
    dplyr::ungroup() |> 
    dplyr::select(-key_id) |>
    # Replace shell variables with the file name they point to, for example the white list
    dplyr::mutate(value = purrr::map_chr(value, \(v) {
      vars <- stringr::str_match_all(v, "\\$\\{?([A-Za-z_][A-Za-z0-9_]*)\\}?")[[1]][, 2]
      for (var in vars) {
        if (var %in% base::names(variables)) {
          v <- stringr::str_replace(v, stringr::fixed(paste0("$", var)), base::basename(variables[[var]]))
          v <- stringr::str_replace(v, stringr::fixed(paste0("${", var, "}")), base::basename(variables[[var]]))
        }
      }
      v
    }))
}

# Parse all scripts -------------------------------------------------------
star_params <- purrr::imap(paths, \(path, dataset) {
  lines <- read_script(path)
  variables <- get_variables(lines)

  # STAR alignment commands (the ones with --soloType)
  commands <- lines[stringr::str_detect(lines, "^\\s*STAR\\s") & stringr::str_detect(lines, "--soloType")]

  if (base::length(commands) == 0) {
    warning(glue::glue("No STAR command found for {dataset}"))
    return(NULL)
  }

  purrr::imap(commands, \(cmd, i) {
    parse_star(cmd, variables) |>
      dplyr::mutate(dataset = dataset, command = i, .before = 1)
  }) |>
    purrr::list_rbind()
}) |>
  purrr::list_rbind()

# Wide table, one row per command
table_out <- star_params |>
  dplyr::filter(!parameter %in% drop_parameters) |>
  tidyr::pivot_wider(
    id_cols = c(dataset, command),
    names_from = parameter,
    values_from = value
  ) |>
  dplyr::relocate(
    tidyselect::any_of(c("soloType", "soloFeatures", "soloStrand", "soloCBwhitelist",
                         "soloCBmatchWLtype", "soloCBstart", "soloCBlen", "soloUMIstart",
                         "soloUMIlen", "soloUMIdedup", "soloUMIfiltering")),
    .after = command
  ) |>
  dplyr::arrange(dataset, command)

# Checks ------------------------------------------------------------------
stopifnot("Number of datasets does not equal number of scripts" = dplyr::n_distinct(table_out$dataset) == base::length(paths))

# Unresolved shell variables
unresolved <- star_params |>
  dplyr::filter(stringr::str_detect(value, "\\$"), !parameter %in% drop_parameters)

if (base::nrow(unresolved) > 0) {
  print("Parameters with unresolved shell variables:")
  print(unresolved, n = Inf)
}

# Save --------------------------------------------------------------------
vroom::vroom_write(
  table_out,
  file.path(out_path, "supplementary_table_alignment_parameters.csv"),
  delim = ",",
  na = ""
)

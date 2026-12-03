# Description -------------------------------------------------------------
# Disclaimer: This script was drafted with CLAUDE, based on my previous scripts.
# This has been inspected and run manually by me, adding comments and changes where needed. 
#
# Supplementary table: canonical marker gene sets.
# One row per gene set and gene (long format), with the cell type, the references of the set,
# and whether the gene symbol was found in the atlas. Genes not found were skipped by UCell
# (missing_genes = "skip"), so only genes with found_in_data = TRUE were used for scoring.
#
# The gene sets are the ones saved by canonical_marker_genes.ipynb, i.e. after removing genes
# shared between sets of the same family (acinar, endothelial, stellate).
#
# The sources are DOIs, looked up in data/reference.txt
# (BibTeX export from EndNote).
#
# Inputs
#   data/supplementary_files/canonical_marker_genes.csv
#   data/anndata/AH_combined.h5ad   (only the gene names, var/gene_symbol/values, are read)
#   data/reference.txt              (BibTeX export from EndNote)
#
# Outputs (data/supplementary_files/tables/)
#   supplementary_table_canonical_marker_gene_sets.csv
#
# in terminal: Rscript islet_cartography_scrna/scripts/supplementary_files/table_canonical_marker_gene_sets_v2.R

# Set up ------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
out_path <- here::here("islet_cartography_scrna/data/supplementary_files/tables")
create_directories(out_path)

# References: BibTeX export from EndNote, keys are EndNote record numbers (RN)
references_path <- here::here("islet_cartography_scrna/data/reference.txt")

# Source of each gene set: EndNote record numbers (RN..) or DOIs, separated by ";".
# RN55 = PanglaoDB, RN58 = Tosti, RN59 = Craig-Schapiro, RN60 = Sakhneny, RN2 = Baron,
# RN54 = Azimuth (HuBMAP pancreas reference), RN53 = HuBMAP data portal, RN61 = Kadiyala,
# RN62 = Biocompare mast cell guide, RN7 = van Gurp
gene_set_sources <- tibble::tribble(
  ~gene_set,            ~cell_type,              ~sources,
  "acinar",             "Acinar",                "RN55",
  "acinar_i",           "Acinar (idling)",       "RN58",
  "acinar_reg",         "Acinar (REG+)",         "RN58",
  "acinar_s",           "Acinar (secretory)",    "RN58",
  "endothelial",        "Endothelial",           "RN55",
  "islet_endothelial",  "Islet endothelial",     "RN59",
  "acinar_endothelial", "Acinar endothelial",    "RN59",
  "pericyte",           "Pericyte",              "RN55;RN60",
  "ductal_mucin",       "Ductal (mucin)",        "RN2",
  "ductal",             "Ductal",                "RN55",
  "schwann",            "Schwann",               "RN54;RN53",
  "stellate",           "Stellate",              "RN55",
  "stellate_q",         "Stellate (quiescent)",  "RN54;RN53",
  "stellate_a",         "Stellate (activated)",  "RN54;RN53",
  "myeloid",            "Myeloid",               "RN61",
  "mast",               "Mast",                  "RN62",
  "cycling",            "Cycling",               "RN54;RN53",
  "alpha",              "Alpha",                 "RN7", 
  "beta",               "Beta",                  "RN7", 
  "delta",              "Delta",                 "RN7", 
  "gamma",              "Gamma",                 "RN7", 
  "epsilon",            "Epsilon",               "RN54;RN53"
)

# Helper functions --------------------------------------------------------
# Read a BibTeX file exported from EndNote into a table (one row per reference)
#' Title
#'
#' @param path 
#'
#' @returns
#' @export
#'
#' @examples
read_bibtex <- function(path) {
  text <- base::paste(base::readLines(path, encoding = "UTF-8", warn = FALSE), collapse = "\n")
  entries <- stringr::str_split(text, "\\n(?=@)")[[1]] # split each entry by newline followed by @
  
  # Build a regex that finds one BibTeX field (e.g. `title = {Some Title},`) and
  # captures its value, i.e. the text between the braces.
  get_field <- function(entry, field) {
    stringr::str_match(
      entry,
      stringr::regex(base::paste0("\\n\\s*", field, "\\s*=\\s*\\{(.*?)\\},?\\s*(\\n|$)"),
                     dotall = TRUE, ignore_case = TRUE)
    )[, 2]
  }

  tibble::tibble(
    key = stringr::str_match(entries, "^\\s*@\\w+\\{([^,]+),")[, 2],
    author = purrr::map_chr(entries, get_field, "author"),
    year = purrr::map_chr(entries, get_field, "year"),
    title = purrr::map_chr(entries, get_field, "title"),
    journal = purrr::map_chr(entries, get_field, "journal"),
    doi = purrr::map_chr(entries, get_field, "DOI"),
    url = purrr::map_chr(entries, get_field, "url")
  ) |>
    dplyr::mutate(
      doi = stringr::str_to_lower(stringr::str_remove(doi, "^https?://(dx\\.)?doi\\.org/")),
      # First author: surname before the comma, otherwise the whole name (e.g. a consortium)
      first_author = stringr::str_split_i(author, " and ", 1),
      first_author = dplyr::if_else(stringr::str_detect(first_author, ","),
                                    stringr::str_extract(first_author, "^[^,]+"),
                                    first_author),
      et_al = dplyr::if_else(stringr::str_detect(author, " and "), " et al.", ""),
      citation = base::paste0(
        first_author, et_al,
        dplyr::if_else(base::is.na(year), "", base::paste0(" (", year, ")")),
        ". ", title,
        dplyr::if_else(base::is.na(journal), "", base::paste0(". ", journal)),
        dplyr::if_else(base::is.na(doi),
                       dplyr::if_else(base::is.na(url), "", base::paste0(". ", url)),
                       base::paste0(". doi:", doi))
      )
    )
}

# Load --------------------------------------------------------------------
gene_sets <- vroom::vroom(
  here::here("islet_cartography_scrna/data/supplementary_files/canonical_marker_genes.csv"),
  col_types = vroom::cols(.default = vroom::col_character()),
  show_col_types = FALSE
)

# The var index is called "gene_symbol" in this file (attribute _index = "gene_symbol"),
# and it is stored as a nullable string array, so the names are in var/gene_symbol/values
genes_in_data <- rhdf5::h5read(
  here::here("islet_cartography_scrna/data/anndata/AH_combined.h5ad"),
  "var/gene_symbol/values"
)
rhdf5::h5closeAll()

stopifnot("No genes were found!" = base::length(genes_in_data) > 0, base::is.character(genes_in_data))
print(glue::glue("{length(genes_in_data)} genes in the data"))

references <- read_bibtex(references_path)
print(glue::glue("{nrow(references)} references in reference.txt"))

# Match sources to references ---------------------------------------------
# By EndNote key (RN..)
sources_long <- gene_set_sources |>
  dplyr::mutate(source_id = sources) |>
  tidyr::separate_longer_delim(source_id, delim = ";") |>
  dplyr::mutate(
    source_id = stringr::str_trim(source_id),
    is_key = stringr::str_detect(source_id, "^RN[0-9]+$")
  ) |>
  # Match by key
  dplyr::left_join(
    references |> dplyr::select(key, citation_key = citation, doi_key = doi),
    by = c("source_id" = "key")
  )

# One row per gene set
gene_set_references <- sources_long |>
  dplyr::group_by(gene_set, cell_type) |>
  dplyr::summarise(
    references = base::paste(citation_key, collapse = "; "),
    doi = base::paste(stats::na.omit(doi_key), collapse = "; "),
    endnote_keys = base::paste(stats::na.omit(source_id), collapse = "; ")
  ) |> 
  dplyr::ungroup()


# Genes in atlas ----------------------------------------------------------
table_out <- gene_sets |>
  dplyr::rename(gene_set = cell_type) |>
  tidyr::pivot_longer(-gene_set, names_to = "position", values_to = "gene_symbol") |>
  dplyr::filter(!base::is.na(gene_symbol), gene_symbol != "") |>
  dplyr::select(-position) |>
  dplyr::distinct() |>
  dplyr::mutate(found_in_data = gene_symbol %in% genes_in_data) |>
  dplyr::left_join(gene_set_references, by = "gene_set") |>
  dplyr::relocate(gene_set, cell_type, references, doi)

# Checks ------------------------------------------------------------------
# Every gene set in the csv must have a source, and every source must be a gene set in the csv
stopifnot("gene has no source!" =
  base::all(table_out$gene_set %in% gene_set_sources$gene_set),
  "source has no gene!" =
  base::all(gene_set_sources$gene_set %in% table_out$gene_set)
)

# Summary per set: number of genes and genes not found in the data
set_summary <- table_out |>
  dplyr::group_by(gene_set) |>
  dplyr::summarise(
    n_genes = dplyr::n(),
    n_found = base::sum(found_in_data),
    not_found = base::paste(gene_symbol[!found_in_data], collapse = ", "),
    .groups = "drop"
  )
print(set_summary, n = Inf, width = Inf)

# Save --------------------------------------------------------------------
vroom::vroom_write(
  table_out,
  file.path(out_path, "supplementary_table_canonical_marker_gene_sets.csv"),
  delim = ","
)

# Description -------------------------------------------------------------
# cell type agreement

# Setup -------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
base::source(here::here("islet_cartography_scrna/scripts/misc/marker_genes_functions.R"))
set.seed(1000)

iridescent <- khroma::color("iridescent")

# Load --------------------------------------------------------------------
# Current meta data
meta <- vroom::vroom(here::here("islet_cartography_scrna/data/annotate/files/obs.csv")) 

# calculate % of unlabeled cells
not_anno <- meta |> 
  dplyr::mutate(not_annotated = dplyr::if_else(study_cell_annotation_harmonized %in% c("unknown", "excluded"), 
                                               "no_anno", "anno")) |> 
  dplyr::group_by(not_annotated) |> 
  dplyr::tally() |> 
  dplyr::ungroup() |> 
  dplyr::mutate(perc = n/sum(n))

# remove cells labeled as "excluded or unknown"
meta_flt <- meta |> 
  dplyr::filter(!study_cell_annotation_harmonized %in% c("unknown", "excluded"))

# Broad annotation --------------------------------------------------------
confusion <- meta_flt |>
  dplyr::count(cell_type_broad, 
               study_cell_annotation_harmonized, 
               name = "n") |>
  tidyr::complete(
    cell_type_broad,
    study_cell_annotation_harmonized,
    fill = list(n = 0)
  ) |> 
  dplyr::group_by(cell_type_broad) |>
  dplyr::mutate(pct = n / sum(n)) |>
  dplyr::ungroup() 

# of the cells I labeled X, what fraction were called Y by the study
pdf(
  file = paste0(here::here("islet_cartography_scrna/data/annotate/plot/annotation_agreement_cell_type_broad.pdf")),
  height = 2,
  width = 3)
confusion |>
  ggplot2::ggplot(ggplot2::aes(x = study_cell_annotation_harmonized, y = cell_type_broad, fill = pct)) +
  ggplot2::geom_tile(color = "white") +
  ggplot2::scale_fill_gradientn(colors = iridescent(5), limits=c(0,1)) +
  ggplot2::labs(
    x = "Study annotation",
    y = "Cell type broad",
    fill = "Fraction of\n cell type broad"
  ) +
  ggplot2::scale_y_discrete(
    labels = function(y)(
      stringr::str_to_sentence(gsub("_", " ", y))
    )
  ) +
  ggplot2::scale_x_discrete(
    labels = function(y)(
      stringr::str_to_sentence(gsub("_", " ", y))
    )
  ) +
  my_theme() +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5))
dev.off()


# cell type ---------------------------------------------------------------
confusion <- meta_flt |>
  dplyr::count(cell_type, 
               study_cell_annotation_harmonized, 
               name = "n") |>
  tidyr::complete(
    cell_type,
    study_cell_annotation_harmonized,
    fill = list(n = 0)
  ) |> 
  dplyr::group_by(cell_type) |>
  dplyr::mutate(pct = n / sum(n)) |>
  dplyr::ungroup() 

# of the cells I labeled X, what fraction were called Y by the study
pdf(
  file = paste0(here::here("islet_cartography_scrna/data/annotate/plot/annotation_agreement_cell_type.pdf")),
  height = 2,
  width = 3)
confusion |>
  ggplot2::ggplot(ggplot2::aes(x = study_cell_annotation_harmonized, y = cell_type, fill = pct)) +
  ggplot2::geom_tile(color = "white") +
  ggplot2::scale_fill_gradientn(colors = iridescent(5), limits=c(0,1)) +
  ggplot2::labs(
    x = "Study annotation",
    y = "Cell type",
    fill = "Fraction of\n cell type"
  ) +
  ggplot2::scale_y_discrete(
    labels = function(y)(
      stringr::str_to_sentence(gsub("_", " ", y))
    )
  ) +
  ggplot2::scale_x_discrete(
    labels = function(y)(
      stringr::str_to_sentence(gsub("_", " ", y))
    )
  ) +
  my_theme() +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5))
dev.off()


# Per dataset Broad annotation --------------------------------------------------------
confusion <- meta_flt |>
  dplyr::count(ic_id_dataset,
               cell_type_broad, 
               study_cell_annotation_harmonized, 
               name = "n") |>
  tidyr::complete(
    ic_id_dataset,
    cell_type_broad,
    study_cell_annotation_harmonized,
    fill = list(n = 0)
  ) |> 
  dplyr::group_by(ic_id_dataset, cell_type_broad) |>
  dplyr::mutate(pct = n / sum(n)) |>
  dplyr::ungroup() |> 
  tidyr::drop_na() |> 
  dplyr::mutate(sort_number = as.numeric(stringr::str_remove(ic_id_dataset, "ic_")))

pdf(
  file = paste0(here::here("islet_cartography_scrna/data/annotate/plot/annotation_agreement_cell_type_broad_dataset.pdf")),
  height = 5,
  width = 6)
confusion |>
  ggplot2::ggplot(ggplot2::aes(x = study_cell_annotation_harmonized, y = cell_type_broad, fill = pct)) +
  ggplot2::geom_tile(color = "white") +
  ggplot2::scale_fill_gradientn(colors = iridescent(5), limits = c(0, 1)) +
  ggplot2::facet_wrap(~ sort_number, scale = "free_y", 
                      labeller = labeller(
    sort_number = function(x)
      paste0("IC ", x)
      )) +
  ggplot2::scale_y_discrete(
    labels = function(y)(
      stringr::str_to_sentence(gsub("_", " ", y))
    )
  ) +
  ggplot2::scale_x_discrete(
    labels = function(y)(
      stringr::str_to_sentence(gsub("_", " ", y))
    )
  ) +
  ggplot2::labs(
    x = "Study annotation",
    y = "Cell type broad",
    fill = "Fraction of\nmy label"
  ) +
  my_theme() +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5))
dev.off()

# Per dataset annotation --------------------------------------------------------
confusion <- meta_flt |>
  dplyr::count(ic_id_dataset,
               cell_type, 
               study_cell_annotation_harmonized, 
               name = "n") |>
  tidyr::complete(
    ic_id_dataset,
    cell_type,
    study_cell_annotation_harmonized,
    fill = list(n = 0)
  ) |> 
  dplyr::group_by(ic_id_dataset, cell_type) |>
  dplyr::mutate(pct = n / sum(n)) |>
  dplyr::ungroup() |> 
  tidyr::drop_na() |> 
  dplyr::mutate(sort_number = as.numeric(stringr::str_remove(ic_id_dataset, "ic_")))

pdf(
  file = paste0(here::here("islet_cartography_scrna/data/annotate/plot/annotation_agreement_cell_type_dataset.pdf")),
  height = 6,
  width = 8)
confusion |>
  ggplot2::ggplot(ggplot2::aes(x = study_cell_annotation_harmonized, y = cell_type, fill = pct)) +
  ggplot2::geom_tile(color = "white") +
  ggplot2::scale_fill_gradientn(colors = iridescent(5), limits = c(0, 1)) +
  ggplot2::facet_wrap(~ sort_number, scale = "free_y", 
                      labeller = labeller(
                        sort_number = function(x)
                          paste0("IC ", x)
                      )) +
  ggplot2::scale_y_discrete(
    labels = function(y)(
      stringr::str_to_sentence(gsub("_", " ", y))
    )
  ) +
  ggplot2::scale_x_discrete(
    labels = function(y)(
      stringr::str_to_sentence(gsub("_", " ", y))
    )
  ) +
  ggplot2::labs(
    x = "Study annotation",
    y = "Cell type",
    fill = "Fraction of\nmy label"
  ) +
  my_theme() +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5))
dev.off()



# % of not labled cells ---------------------------------------------------
dataset_order <- meta_flt |> 
  dplyr::distinct(ic_id_dataset) |> 
  dplyr::mutate(rank = as.numeric(stringr::str_remove(ic_id_dataset, "ic_"))) |> 
  dplyr::arrange(rank) |> 
  dplyr::pull(ic_id_dataset)

#  Calculate % of unlabeled cells
not_anno <- meta |> 
  dplyr::mutate(not_annotated = dplyr::if_else(study_cell_annotation_harmonized %in% c("unknown", "excluded"), 
                                               "no_anno", "anno")) |> 
  dplyr::group_by(not_annotated, ic_id_dataset) |> 
  dplyr::tally() |> 
  dplyr::group_by(ic_id_dataset) |> 
  dplyr::mutate(perc = (n/sum(n)),
                ic_id_dataset = factor(ic_id_dataset, levels = dataset_order)) |> 
  dplyr::ungroup() |> 
  dplyr::filter(not_annotated == "no_anno")
pdf(
  file = paste0(here::here("islet_cartography_scrna/data/annotate/plot/annotation_unknown_fraction.pdf")),
  height = 2,
  width = 2.5)
not_anno |> 
  ggplot2::ggplot(ggplot2::aes(x = ic_id_dataset, y = perc)) +
  ggplot2::geom_bar(stat= "identity") +
  ggplot2::scale_x_discrete(
    labels = function(y)(
      stringr::str_to_upper(gsub("_", " ", y))
    )
  ) +
  ggplot2::labs(
    x = "IC ID Dataset",
    y = "Fraction of unknown cells") +
  my_theme() +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5))
dev.off()

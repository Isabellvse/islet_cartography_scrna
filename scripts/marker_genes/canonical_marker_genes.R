# Description -------------------------------------------------------------
# Plot Ucell scores of canonical marker genes scores

# Setup -------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
base::source(here::here("islet_cartography_scrna/scripts/misc/marker_genes_functions.R"))
set.seed(1000)

iridescent <- khroma::color("iridescent")

# Load --------------------------------------------------------------------
ucell <- vroom::vroom(here::here("islet_cartography_scrna/data/annotate/files/ucell_canonical_genes.csv")) |> 
  dplyr::rename(barcode = "...1") |> 
  dplyr::rename(endothelial_islet = islet_endothelial,
                endothelial_acinar = acinar_endothelial)

# Permutation test --------------------------------------------------------
# Calculate mean original score
orig_score <- ucell |> 
  dplyr::group_by(cell_type) |> 
  dplyr::summarise(dplyr::across(.cols = tidyselect::where(is.numeric), .fns = mean,  .names = "{.col}")) |> 
  dplyr::ungroup() |> 
  tidyr::pivot_longer(tidyselect::where(is.numeric), names_to = "gene_set", values_to = paste0("orig_score"))

# Is this cell type's UCell score for this gene set higher than we'd expect by random chance?
# Permutation test
perm_score <- purrr::map(1:1000, function(i) {
  perm_test <- ucell |>
    dplyr::mutate(cell_type = sample(cell_type)) |>
    dplyr::summarise(
      dplyr::across(tidyselect::where(is.numeric), mean),
      .by = cell_type
    ) |>
    tidyr::pivot_longer(-cell_type, names_to = "gene_set", values_to = "perm_score")
  
  is_higher <- orig_score |>
    dplyr::left_join(perm_test, by = c("cell_type", "gene_set")) |>
    dplyr::transmute(is_higher = as.numeric(orig_score <= perm_score)) # drops all not newly made columns
  
  names(is_higher) <- paste0("is_higher_", i)
  return(is_higher)
}) |>
  dplyr::bind_cols()

# add ID columns 
perm_score <- dplyr::bind_cols(orig_score |> dplyr::select(cell_type, gene_set, orig_score), perm_score)

# Calculate the global mean for each geneset
global_mean <- ucell |> 
  dplyr::summarise(dplyr::across(.cols = tidyselect::where(is.numeric), .fns = mean,  .names = "{.col}")) |> 
  tidyr::pivot_longer(tidyselect::where(is.numeric), names_to = "gene_set", values_to = paste0("global_mean"))


# The star indicates gene lists, which have an fdr less than 0.05, and a difference between the original score and 
# the global mean ucell score for a geneset, should be greater then 0.1. 
# there by disregarding gene set scores that are already low in a specific cell type and therefore might become
# significant during the permutation test due to random change anyway. 

test <- perm_score |>
  dplyr::left_join(global_mean, by = "gene_set") |> 
  dplyr::filter(!gene_set %in% c("acinar_i", "acinar_reg", "acinar_s", 
                                      "endothelial_acinar", "endothelial_islet", 
                                      "stellate_a", "stellate_q")) |> 
  dplyr::mutate(
    sum   = rowSums(dplyr::across(tidyselect::starts_with("is_higher"))),
    p_val = (sum + 1) / (1000 + 1),
    fdr = stats::p.adjust(p_val, method = "BH"),
    diff= orig_score - global_mean) |> 
  dplyr::group_by(gene_set) |> 
  dplyr::mutate(scaled = (orig_score - min(orig_score)) / (max(orig_score) - min(orig_score)),
                star = dplyr::if_else(fdr <= 0.05 & diff >= 0.1, "*", "")) |> 
  dplyr::ungroup() |> 
  dplyr::select(cell_type, gene_set, orig_score, global_mean, diff, scaled, sum, p_val, fdr, star) 

pdf(
  file = paste0(here::here("islet_cartography_scrna/data/annotate/plot/scaled_ucell_score_heatmap.pdf")),
  height = 2,
  width = 3)
test |> 
  ggplot2::ggplot(ggplot2::aes(y = cell_type, x = gene_set, fill = scaled)) +
  ggplot2::geom_tile() +
  ggplot2::geom_text(ggplot2::aes(label = star), color = "white", size = 3) +
  ggplot2::scale_fill_gradientn(colors = iridescent(5), limits=c(0,1)) +
  ggplot2::labs(y = "Cell type",
                x = "Gene set",
                fill = "UCell score\n(min-max\ncolumns)") +
  my_theme() +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5))
dev.off()

pdf(
  file = paste0(here::here("islet_cartography_scrna/data/annotate/plot/orig_ucell_score_heatmap.pdf")),
  height = 2,
  width = 3)
test |> 
  ggplot2::ggplot(ggplot2::aes(y = cell_type, x = gene_set, fill = orig_score)) +
  ggplot2::geom_tile() +
  ggplot2::geom_text(ggplot2::aes(label = star), color = "black", size = 3) +
  ggplot2::scale_fill_gradientn(colors = iridescent(5), limits=c(0,0.5)) +
  ggplot2::labs(y = "Cell type",
                x = "Gene set",
                fill = "Original\nUCell score") +
  my_theme() +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5))
dev.off()

# Boxplot of subtypes -----------------------------------------------------
plot_perm <- function(ucell_score, cell_types, gene_sets, add_star = FALSE){
  test <- perm_score |>
    dplyr::left_join(global_mean, by = "gene_set") |> 
    dplyr::filter(gene_set %in% gene_sets) |> 
    dplyr::mutate(
      sum   = rowSums(dplyr::across(tidyselect::starts_with("is_higher"))),
      p_val = (sum + 1) / (1000 + 1),
      fdr = stats::p.adjust(p_val, method = "BH"),
      diff= orig_score - global_mean) |> 
    dplyr::group_by(gene_set) |> 
    dplyr::mutate(scaled = (orig_score - min(orig_score)) / (max(orig_score) - min(orig_score)),
                  star = dplyr::if_else(fdr <= 0.05 & diff >= 0.1, "*", "")) |> 
    dplyr::ungroup() |> 
    dplyr::select(cell_type, gene_set, star) |> 
    dplyr::filter(cell_type %in% cell_types)
  
  p <- ucell |> 
    dplyr::filter(cell_type %in% cell_types) |> 
    dplyr::select(barcode, cell_type, tidyselect::all_of(gene_sets)) |> 
    tidyr::pivot_longer(cols = tidyselect::where(is.numeric), names_to = "gene_set") |> 
    ggplot2::ggplot(ggplot2::aes(x = gene_set, y = value, fill = cell_type)) +
    ggplot2::geom_boxplot(outlier.size = 0.1) +
    ggplot2::facet_wrap(~cell_type, labeller = labeller(
      cell_type = function(x)
        ggplot2::label_wrap_gen(width = 10)(
          stringr::str_to_sentence(gsub("_", " ", x))
        ))) +
    ggplot2::scale_fill_manual(values = cell_type_colors) +
    ggplot2::labs(x = "Gene set",
                  y = "UCell score (per barcode)") +
    ggplot2::ylim(c(0,1)) +
    my_theme() +
    ggplot2::theme(legend.position = "none",
                   axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1))
  
  if (add_star) {
    p <- p + ggplot2::geom_text(data = test, mapping = ggplot2::aes(x = gene_set, y = 1, label = star))
    }
  
  return(p)
  
  }

pdf(
  file = paste0(here::here("islet_cartography_scrna/data/annotate/plot/orig_ucell_score_per_cell_subtypes.pdf")),
  height = 2.5,
  width = 2)
plot_perm(ucell_score = ucell, cell_types = c("acinar", "acinar_reg_plus"), gene_sets = c("acinar", "acinar_reg")) +
  ggplot2::theme(axis.title.x = ggplot2::element_blank()) +
  plot_perm(ucell_score = ucell, cell_types = c("endothelial"), gene_sets = c("endothelial_acinar", "endothelial_islet")) +
  ggplot2::theme(axis.title.y = ggplot2::element_blank(),
                 axis.line.y =  ggplot2::element_blank(),
                 axis.ticks.y =  ggplot2::element_blank(),
                 axis.text.y =  ggplot2::element_blank()) +
  plot_perm(ucell_score = ucell, cell_types = c("stellate_quiescent", "stellate_activated"), gene_sets = c("stellate_q", "stellate_a")) +
    ggplot2::theme(axis.title.y = ggplot2::element_blank(),
                   axis.line.y =  ggplot2::element_blank(),
                   axis.ticks.y =  ggplot2::element_blank(),
                   axis.text.y =  ggplot2::element_blank(),
                   axis.title.x = ggplot2::element_blank())  +
  patchwork::plot_layout(widths = c(1, 0.5, 1))
dev.off()


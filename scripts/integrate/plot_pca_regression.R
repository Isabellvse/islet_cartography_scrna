# Description -------------------------------------------------------------
# Plot PCA regression results

# Set up ------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
set.seed(1000)

# load --------------------------------------------------------------------
res <- vroom::vroom(here::here("islet_cartography_scrna/data/integrate/files/pcr_permutation_results.csv"))
perm_res <- vroom::vroom(here::here("islet_cartography_scrna/data/integrate/files/pcr_permutation_r2.csv")) |> 
  dplyr::select(-1)

order_cov <- res |> 
  dplyr::arrange(observed_r2) |> 
  dplyr::pull(covariate)

pdf(here::here("islet_cartography_scrna/data/integrate/files/pcr_permutation_plot.pdf"),
    width = 2,
    height = 2)
perm_res |> tidyr::pivot_longer(tidyselect::everything(), names_to = "covariate", values_to = "permuted_r2") |> 
  dplyr::left_join(res, by = "covariate") |> 
  dplyr::mutate(covariate = factor(covariate, levels = order_cov)) |> 
  # Report p as 0.0001 as this is the minial p you can get with 10.000 permutations
  dplyr::mutate(p_label = dplyr::if_else(empirical_p <= 1 / 10001, "< 0.0001",
                                         format(empirical_p, digits = 2))) |> 
  ggplot2::ggplot(ggplot2::aes(x = permuted_r2, y = covariate)) +
  ggplot2::geom_boxplot(fill = "#CC8963", outlier.size = 0.5) +
  ggplot2::geom_point(data = ~.x |> dplyr::distinct(covariate, observed_r2),
                      ggplot2::aes(x = observed_r2, y = covariate), shape = 3, color = "#5875a5") +
  ggplot2::geom_text(data = ~.x |> dplyr::distinct(covariate, observed_r2, p_label),
                      ggplot2::aes(x = 10.5, y = covariate, 
                                   label = paste0("p = ", p_label)), 
                     size =1) +
  ggplot2::scale_x_log10(breaks = scales::trans_breaks("log10", \(x) 10^x),
                         labels = scales::trans_format("log10", scales::math_format(10^.x))) +
  ggplot2::scale_y_discrete(labels = function(x) stringr::str_to_title(x) |> 
                              stringr::str_replace_all("_", " ")) +
  ggplot2::labs(x = "Variance explained by covariate (PCR R²)", y = NULL) +
  my_theme()
dev.off()
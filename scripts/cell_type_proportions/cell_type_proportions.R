# Description -------------------------------------------------------------
# Cell type proportion annotations using binomial mixed models
# Cell type proportions were modelled using a binomial generalised linear mixed model (GLMM) 
# implemented in glmmTMB. For each cell type, the number of cells of that type per sample was 
# modelled against the total number of cells in that sample using cbind(n_cells, total - n_cells), 
# which specifies the number of successes (cells of the target type) and failures (all other cells) respectively. 

# Set up ------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
set.seed(1000)
library(glmmTMB)
library(emmeans)

create_directories(list(here::here("islet_cartography_scrna/data/cell_type_proportions"),
                        here::here("islet_cartography_scrna/data/cell_type_proportions/plot"),
                        here::here("islet_cartography_scrna/data/cell_type_proportions/files")))

# Load --------------------------------------------------------------------
meta <- vroom::vroom(here::here("islet_cartography_scrna/data/annotate/files/obs.csv"))
exclude_donors <- vroom::vroom(here::here("islet_cartography_scrna/data/excluded_donors.csv"))

# Preprocess - filter donors ----------------------------------------------
# Keep single-dataset donors + 10x versions of multi-dataset donors
meta_filtered <- meta |> 
  dplyr::anti_join(y = exclude_donors)

stopifnot(
  meta_filtered |> 
    dplyr::distinct(ic_id_donor_overall, ic_id_dataset) |> 
    dplyr::add_count(ic_id_donor_overall) |> 
    dplyr::pull(n) |> 
    max() == 1
)

print(glue::glue("Removed {nrow(meta) - nrow(meta_filtered)} observations"))

# preprocess data for model -----------------------------------------------
# Number of cell per donor per study
cell_counts <- meta_filtered |> 
  dplyr::group_by(ic_id_dataset, ic_id_donor_overall, cell_type_broad) |>
  dplyr::summarise(n_cells = dplyr::n(), .groups = 'drop') |>
  dplyr::group_by(ic_id_dataset, ic_id_donor_overall) |>  
  dplyr::mutate(total = sum(n_cells)) |>
  dplyr::ungroup()

# donor level meta data
meta_counts <- meta_filtered |>
  dplyr::select(ic_id_donor_overall, ic_id_dataset,
                disease_hba1c, sex_predicted) |>
  dplyr::distinct() |>
  dplyr::left_join(
    cell_counts,
    by = c("ic_id_dataset", "ic_id_donor_overall")) |>
  dplyr::mutate(
    disease_hba1c = factor(disease_hba1c, levels = c("nd", "pre", "t2d")),
    sex_predicted      = factor(sex_predicted, levels = c("m", "f")),
    ic_id_dataset      = factor(ic_id_dataset)
  )

# Meta analysis -----------------------------------------------------------
# Nest data into cell type per dataset.
# keep track of is sex is confounded
# count number of donors in each disease
# remove pre-diabetic donors
# keep only datasets where sex is not confounded and both disease states are present
per_dataset <- meta_counts |> 
  dplyr::filter(!disease_hba1c == "pre") |> 
  tidyr::nest(.by = c("ic_id_dataset", "cell_type_broad")) |> 
  dplyr::mutate(n_disease = purrr::map(data, \(df) {df |> 
      dplyr::summarise(n = dplyr::n_distinct(disease_hba1c))} |> 
        dplyr::pull(n)),
      n_sex = purrr::map(data, \(df) {df |> 
          dplyr::group_by(disease_hba1c) |> 
          dplyr::summarise(n = dplyr::n_distinct(sex_predicted)) |> 
          dplyr::ungroup()}),
      sex_confounded = purrr::map_lgl(n_sex, \(x) any(x$n < 2)),
      n_donors = purrr::map(data, \(df) {df |> 
          dplyr::group_by(disease_hba1c) |> 
          dplyr::summarise(n = dplyr::n_distinct(ic_id_donor_overall)) |> 
          dplyr::ungroup() |> 
          tidyr::pivot_wider(names_from = disease_hba1c, values_from = n, names_prefix = "n_")})) |> 
  tidyr::unnest(n_donors) |> 
  dplyr::filter(n_disease > 1, !sex_confounded)

# Save number of donors
pdf(
  file = here::here("islet_cartography_scrna/data/cell_type_proportions/plot/number_of_donors_dataset_nd_t2d.pdf"),
  height = 1.5,
  width = 5)
per_dataset |> 
  dplyr::select(-data, -n_disease, -n_sex) |> 
  tidyr::pivot_longer(tidyselect::where(is.numeric), names_to = "disease", values_to = "n") |> 
  ggplot2::ggplot(ggplot2::aes(y = ic_id_dataset, x = n, fill = disease)) +
  ggplot2::geom_bar(stat = "identity", position = ggplot2::position_dodge()) +
  ggplot2::facet_wrap(~cell_type_broad, nrow = 1, 
                      labeller = labeller(
                        cell_type_broad = function(x)
                          ggplot2::label_wrap_gen(width = 10)(stringr::str_to_sentence(gsub("_", " ", x))))) +
  ggplot2::scale_y_discrete(labels = function(x) stringr::str_to_upper(x) |> 
                              stringr::str_replace("_", " ")) +
  ggplot2::scale_x_continuous(breaks = \(x) c(0, max(x)),
                              labels = scales::label_number(drop0trailing = TRUE)) +
  ggplot2::labs(x = "Number of donors",
                y = "Dataset",
                fill = "Disease") +
  my_theme()
dev.off()

# Fit glmm
per_dataset <- per_dataset |> 
  dplyr::mutate(
    fit_result = purrr::map(data, \(df) {
      warn_msg <- NULL
      
      fit <- withCallingHandlers(
        tryCatch(
          glmmTMB::glmmTMB(
            cbind(n_cells, total - n_cells) ~ disease_hba1c + sex_predicted,
            family = betabinomial, data = df),
          error = \(e) {
            list(error = conditionMessage(e))
          }
        ),
        warning = \(w) {
          warn_msg <<- conditionMessage(w)   # capture message, don't stop
          invokeRestart("muffleWarning")     # prevent it from also printing/propagating
        }
      )
      
      list(fit = fit, warning = warn_msg)
    }),
    
    fit        = purrr::map(fit_result, "fit"),
    fit_warning = purrr::map_chr(fit_result, \(x) x$warning %||% NA_character_),
    fit_ok     = purrr::map_lgl(fit, \(f) inherits(f, "glmmTMB")),        # did it produce an object at all
    fit_trusted = fit_ok & is.na(fit_warning)                             # AND had no convergence warning
  ) |> 
  dplyr::select(-fit_result)

# Extract trusted fits
trusted_fit <- per_dataset |> 
  dplyr::filter(fit_trusted)

# How many datasets are in cell types with trusted fits
n_datasets_per_cell_type <- trusted_fit |> dplyr::select(ic_id_dataset, cell_type_broad) |> 
  dplyr::group_by(cell_type_broad) |> 
  dplyr::tally(name = "n_datasets")

# Estimated means ---------------------------------------------------------
# trusted_fit <- trusted_fit |> 
#   dplyr::mutate(emm = purrr::map(fit, \(fit){
#     emmeans::emmeans(fit, ~ disease_hba1c, 
#                      type = "response", 
#                      weights = "proportional")}),
#   contrast = purrr::map(emm, \(emm){
#     emmeans::contrast(emm, method = "pairwise") |> 
#       broom::tidy(conf.int = TRUE)
#   }))

# Find the log odds of being x cells type in t2d
trusted_fit <- trusted_fit |> 
  dplyr::mutate(emm = purrr::map(fit, \(fit){
    emmeans::emmeans(fit, ~ disease_hba1c, 
                     type = "link", 
                     weights = "proportional")}),
    contrast = purrr::map(emm, \(emm){
      emmeans::contrast(emm, method = "revpairwise") |> 
        broom::tidy(conf.int = TRUE)
    }))


# Run meta analysis -------------------------------------------------------
meta_an <- trusted_fit |> 
  dplyr::select(ic_id_dataset, cell_type_broad, contrast, n_nd, n_t2d) |> 
  tidyr::unnest("contrast") |> 
  tidyr::nest(.by = c("cell_type_broad")) |> 
  dplyr::mutate(meta = purrr::map(data, \(df)
    meta::metagen(data = df, 
                  TE = estimate,
                  seTE = std.error,
                  studlab = ic_id_dataset,
                  n.e = n_t2d,
                  n.c = n_nd,
                  prediction = FALSE, 
                  common = FALSE, 
                  random = TRUE,
                  method.random.ci = "HK", 
                  adhoc.hakn.ci = "IQWiG6")),
    loo = purrr::map(meta, \(m) meta::metainf(m, pooled = "random"))) |> 
  dplyr::left_join(n_datasets_per_cell_type)

# Get meta results
meta_plot <- meta_an |> 
  dplyr::mutate(meta = purrr::map(meta, \(m) meta::metabind(list(m))$data)) |> 
  tidyr::unnest(meta) |> 
  dplyr::mutate(fdr = stats::p.adjust(pval, "fdr"),
               star = dplyr::case_when(
                  fdr <= 0.05  ~ "*",
                  .default = ""
                )) 

# order of cells
cell_order <- meta_plot |> dplyr::arrange(TE) |> 
  pull(cell_type_broad)

meta_plot$cell_type_broad <- factor(meta_plot$cell_type_broad, levels = cell_order)
overview <- meta_plot |>  
  ggplot2::ggplot(ggplot2::aes(x = TE, y = cell_type_broad)) +
  ggplot2::geom_pointrange(ggplot2::aes(xmin = lower, xmax = upper), size = 0.1) +
  ggplot2::geom_text(ggplot2::aes(label = star, x = upper + 0.1), 
                     vjust = 0.8, color = "black", size = 5) +
  ggplot2::scale_x_continuous(
    breaks = scales::pretty_breaks(n = 6),
    labels = scales::label_number(accuracy = 0.1)
  ) +
  ggplot2::scale_y_discrete(labels = function(x) stringr::str_to_title(x) |> 
                              stringr::str_replace("_", " ")) +
  ggplot2::labs(title = "The odds of being a cell type in T2D",
                x = "log odds ratio") +
  ggplot2::geom_vline(xintercept = 0) +
  my_theme() +
  ggplot2::theme(axis.title.y = ggplot2::element_blank())

max_n <- max(meta_plot$n_datasets)
n_dataset <- meta_plot |>  
  ggplot2::ggplot(ggplot2::aes(x = n_datasets, y = cell_type_broad)) +
  ggplot2::geom_bar(stat="identity", position = ggplot2::position_dodge()) +
  ggplot2::labs(x = "Number of datasets") +
  ggplot2::scale_x_continuous(
    breaks = c(0, max_n),
    labels = scales::label_number(accuracy = 1),
    expand = ggplot2::expansion(mult = c(0, 0.05))
  )+
  my_theme() +
  ggplot2::theme(axis.text.y = ggplot2::element_blank(),
                 axis.ticks.y = ggplot2::element_blank(),
                 axis.title.y = ggplot2::element_blank())

pdf(here::here("islet_cartography_scrna/data/cell_type_proportions/plot/odds_of_being_a_cell_type_in_t2d.pdf"),
    width = 3,
    height = 2)
overview + n_dataset + patchwork::plot_layout(guides = "collect", widths = c(1, 0.3))
dev.off()

# Forest plots ------------------------------------------------------------
meta_list <- meta_an |>
  dplyr::mutate(meta = purrr::map(meta, forest_plot_meta)) |> 
  dplyr::select(cell_type_broad, meta) |> 
  tibble::deframe()


pdf(here::here("islet_cartography_scrna/data/cell_type_proportions/plot/foresplot_meta.pdf"),
    width = 5,
    height = 2)
meta_list |> 
  purrr::imap(\(df, ct) meta_forest_plot(meta_df = df, title = glue::glue("Odds of being a {ct} cell in T2D"), x_axis = "Log OR"))
dev.off()


# Forest plot loo ---------------------------------------------------------
loo_list <- meta_an |>
  dplyr::mutate(loo = purrr::map(loo, forest_plot_loo)) |> 
  dplyr::select(cell_type_broad, loo) |> 
  tibble::deframe()

pdf(here::here("islet_cartography_scrna/data/cell_type_proportions/plot/foresplot_loo.pdf"),
    width = 5,
    height = 2)
loo_list |> 
  purrr::imap(\(df, ct) loo_forest_plot(loo_df = df, title = glue::glue("Odds of being a {ct} cell in T2D"), x_axis = "Log OR"))
dev.off()

# Save --------------------------------------------------------------------
meta_an |> 
  dplyr::select(cell_type_broad, data) |> 
  tidyr::unnest("data") |> 
  vroom::vroom_write(here::here("islet_cartography_scrna/data/cell_type_proportions/files/odds_ratio_nd_t2d.csv"), delim = ",")









# glmm --------------------------------------------------------------------
fits <- meta_counts |> 
  base::split(~cell_type_broad) |> 
  purrr::map(\(df) {glmmTMB::glmmTMB(
      as.formula("cbind(n_cells, total - n_cells) ~ disease_hba1c + sex_predicted + (1| ic_id_dataset)"), 
      family = betabinomial, data = df)})

coef_results <- fits |> 
  purrr::map(\(fit){
    fit |> broom.mixed::tidy(effects = "fixed")
  })

# estimated means ---------------------------------------------------------
emm_mean <- fits |> 
  purrr::map(\(fit) {emmeans::emmeans(fit, ~ disease_hba1c, 
                     type = "response", 
                     weights = "proportional") |> 
      summary() |> 
      as.data.frame()
  }) |> 
  purrr::list_rbind(names_to = "cell_type_broad")

emm_res <- fits |> 
  purrr::map(\(fit){
    emmeans::emmeans(fit, pairwise ~ disease_hba1c, 
                     adjust = "none",
                     type = "response", 
                     weights = "proportional")$contrasts  |> 
      as.data.frame()
  }) |> 
  purrr::list_rbind(names_to = "cell_type_broad") |> 
  dplyr::mutate(fdr = stats::p.adjust(p.value, method = "fdr"), 
                star = dplyr::if_else(fdr <= 0.05, "*", ""))

# Plot --------------------------------------------------------------------
# get max mean value
emm_max <- emm_mean |> 
  dplyr::group_by(cell_type_broad) |> 
  dplyr::summarise(ymax = max(asymp.UCL), .groups = "drop")

# get significant values
emm_sig <- emm_res |> 
  dplyr::filter(star == "*") |>          # only plot significant ones
  dplyr::left_join(emm_max) |> 
  dplyr::group_by(cell_type_broad) |> 
  dplyr::mutate(y.position = ymax * (1 + 0.12 * dplyr::row_number())) |> 
  tidyr::separate(contrast, into = c("group1", "group2"), sep = " / ") |>
  dplyr::ungroup()

pdf(here::here(glue::glue("islet_cartography_scrna/data/cell_type_proportions/plot/cell_type_broad_proportions.pdf")),
    height = 1.5, 
    width = 7)
emm_mean |>
  ggplot2::ggplot(ggplot2::aes(x = disease_hba1c, y = prob, fill = cell_type_broad)) +
  ggplot2::geom_bar(stat = "identity") +
  ggplot2::geom_errorbar(ggplot2::aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.3) +
  ggpubr::stat_pvalue_manual(
    emm_sig,
    label = "star",
    xmin = "group1", xmax = "group2",
    y.position = "y.position",
    tip.length = NA
  ) +
  ggplot2::facet_wrap(~cell_type_broad, scales = "free_y", nrow = 1, labeller = labeller(
    cell_type_broad = function(x)
      ggplot2::label_wrap_gen(width = 10)(stringr::str_to_title(gsub("_", " ", x))
      ))) +
  ggplot2::scale_x_discrete(
    labels = function(x)(
      stringr::str_to_upper(x))
  ) +
  ggplot2::scale_y_continuous(breaks = scales::pretty_breaks(n = 5)) +
  ggplot2::labs(x = "Disease status",
                y = "Estimated proportion") +
  ggplot2::scale_fill_manual(values = cell_type_broad_colors) +
  my_theme() +
  ggplot2::theme(legend.position = "none",
                 axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1))
dev.off()

# Subtypes ----------------------------------------------------------------
subtype_counts <- meta_filtered |>
  dplyr::group_by(
    ic_id_dataset,
    ic_id_donor_overall,
    cell_type_broad,
    cell_type
  ) |>
  dplyr::summarise(
    n_cells = dplyr::n(),
    .groups = "drop"
  ) |>
  dplyr::group_by(
    ic_id_dataset,
    ic_id_donor_overall,
    cell_type_broad
  ) |>
  dplyr::mutate(
    total_parent = sum(n_cells)
  ) |>
  dplyr::ungroup()

subtype_counts <- meta_filtered |>
  dplyr::select(ic_id_donor_overall, ic_id_dataset,
                disease_hba1c, bmi, sex_predicted, age_years) |>
  dplyr::distinct() |>
  dplyr::left_join(
    subtype_counts,
    by = c("ic_id_dataset", "ic_id_donor_overall")) |>
  dplyr::mutate(
    disease_hba1c = factor(disease_hba1c, levels = c("nd", "pre", "t2d")),
    sex_predicted      = factor(sex_predicted, levels = c("m", "f")),
    ic_id_dataset      = factor(ic_id_dataset),
  )  |>  
  dplyr::filter(cell_type_broad %in% c("stellate", "acinar", "ductal"))

fits_subtype <- subtype_counts |>
  base::split(~cell_type) |>
  purrr::map(\(df) {glmmTMB(
    cbind(n_cells, total_parent - n_cells) ~
      disease_hba1c +
      sex_predicted +
      (1| ic_id_dataset),
    family = betabinomial(),
    data = df)})

# estimated means ---------------------------------------------------------
emm_mean <- fits_subtype  |> 
  purrr::map(\(fit){
    emmeans::emmeans(fit, ~ disease_hba1c, 
                     type = "response",
                     weights = "proportional") |> 
      summary() |> 
      as.data.frame()
  }) |> 
  purrr::list_rbind(names_to = "cell_type")

emm_res <- fits_subtype  |> 
  purrr::map(\(fit){
    emmeans::emmeans(fit, pairwise ~ disease_hba1c, 
                     adjust = "none",
                     type = "response",
                     weights = "proportional")$contrasts  |> 
      as.data.frame()
  }) |> 
  purrr::list_rbind(names_to = "cell_type") |> 
  dplyr::mutate(fdr = stats::p.adjust(p.value, method = "fdr"), 
                star = dplyr::if_else(fdr <= 0.05, "*", ""))
# Plot --------------------------------------------------------------------
# get max mean value
emm_max <- emm_mean |> 
  dplyr::group_by(cell_type) |> 
  dplyr::summarise(ymax = max(asymp.UCL), .groups = "drop")

# get significant values
emm_sig <- emm_res |> 
  dplyr::filter(star == "*") |>          # only plot significant ones
  dplyr::left_join(emm_max) |> 
  dplyr::group_by(cell_type) |> 
  dplyr::mutate(y.position = ymax * (1 + 0.12 * dplyr::row_number())) |> 
  tidyr::separate(contrast, into = c("group1", "group2"), sep = " / ") |>
  dplyr::ungroup()

pdf(here::here(glue::glue("islet_cartography_scrna/data/cell_type_proportions/plot/cell_type_subtype_proportions.pdf")),
    height = 1.5, 
    width = 2.7)
emm_mean |>
  ggplot2::ggplot(ggplot2::aes(x = disease_hba1c, y = prob, fill = cell_type)) +
  ggplot2::geom_bar(stat = "identity") +
  ggplot2::geom_errorbar(ggplot2::aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.3) +
  ggpubr::stat_pvalue_manual(
    emm_sig,
    label = "star",
    xmin = "group1", xmax = "group2",
    y.position = "y.position",
    tip.length = NA
  ) +
  ggplot2::facet_wrap(~cell_type, scales = "free_y", nrow = 1, labeller = labeller(
    cell_type = function(x)
      ggplot2::label_wrap_gen(width = 10)(stringr::str_to_title(gsub("_", " ", x))
      ))) +
  ggplot2::scale_x_discrete(
    labels = function(x)(
      stringr::str_to_upper(x))
  ) +
  ggplot2::scale_y_continuous(breaks = scales::pretty_breaks(n = 5)) +
  ggplot2::labs(x = "Disease status",
                y = "Estimated cell-type proportion") +
  ggplot2::scale_fill_manual(values = cell_type_colors) +
  my_theme() +
  ggplot2::theme(legend.position = "none",
                 axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1))
dev.off()






fits_full <- meta_counts |> 
  base::split(~cell_type_broad) |> 
  purrr::map(\(df) {glmmTMB::glmmTMB(
    cbind(n_cells, total - n_cells) ~ disease_hba1c + sex_predicted + (1| ic_id_dataset), 
    family = betabinomial, data = df)})

fits_reduced <- meta_counts |> 
  base::split(~cell_type_broad) |> 
  purrr::map(\(df) {glmmTMB::glmmTMB(
    cbind(n_cells, total - n_cells) ~ disease_hba1c + (1| ic_id_dataset), 
    family = betabinomial, data = df)})

lrt_results <- purrr::map2(fits_full, fits_reduced, \(full, reduced) {
  anova(reduced, full)
}) |> 
  purrr::list_rbind(names_to = "cell_type_broad")

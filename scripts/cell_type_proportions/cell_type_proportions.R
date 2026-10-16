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
trusted_fit |> dplyr::select(ic_id_dataset, cell_type_broad) |> 
  dplyr::group_by(cell_type_broad) |> 
  dplyr::tally()

# Estimated means ---------------------------------------------------------
trusted_fit <- trusted_fit |> 
  dplyr::mutate(emm = purrr::map(fit, \(fit){
    emmeans::emmeans(fit, ~ disease_hba1c, 
                     type = "response", 
                     weights = "proportional")}),
  contrast = purrr::map(emm, \(emm){
    emmeans::contrast(emm, method = "pairwise") |> 
      broom::tidy(conf.int = TRUE)
  }))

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
  dplyr::mutate(meta = purrr::map(data, \(df){
    meta_analysis(df = df, 
                  TE = estimate,
                  seTE = std.error,
                  studlab = ic_id_dataset,
                  n.e = n_t2d,
                  n.c = n_nd)
  })) |> 
  tidyr::unnest("meta") 

# Get meta results
meta_an |> 
  dplyr::filter(studlab == "metagen (random effects)") |> 
  dplyr::mutate(fdr = stats::p.adjust(pval, "fdr"),
               star = dplyr::case_when(
                  fdr <= 0.05  ~ "*",
                  .default = ""
                )) |> 
  ggplot2::ggplot(ggplot2::aes(x = TE, y = cell_type_broad, color = k)) +
  ggplot2::geom_pointrange(ggplot2::aes(xmin = lower, xmax = upper)) +
  ggplot2::geom_text(ggplot2::aes(label = star, x = upper + 0.1), 
                     vjust = 0.8, color = "black", size = 5) +
  ggplot2::labs(title = "nd and t2d",
                x = "log odds ratio") +
  ggplot2::geom_vline(xintercept = 0)

meta_an |> 
  dplyr::filter(studlab == "metagen (random effects)") |> 
  dplyr::mutate(fdr = stats::p.adjust(pval, "fdr"),
                star = dplyr::case_when(
                  fdr <= 0.05  ~ "*",
                  .default = ""
                )) 

raw_data <- meta_an |> 
  dplyr::select(cell_type_broad, data) |> 
  tidyr::unnest("data") |> 
  dplyr::select(cell_type_broad, ic_id_dataset, TE = estimate, seTE = std.error, 
                lower = conf.low, upper = conf.high) 

meta_an |> 
  dplyr::select(-data) |> 
  dplyr::filter(studlab == "metagen (random effects)") |> 
  dplyr::mutate(ic_id_dataset = "meta") |> 
  dplyr::select(cell_type_broad, ic_id_dataset, TE, seTE, 
                lower, upper) |> 
  dplyr::full_join(raw_data) |> 
  dplyr::mutate(color = dplyr::case_when(ic_id_dataset == "meta" ~ "yes",
                                         .default = "no")) |> 
  ggplot2::ggplot(ggplot2::aes(x = TE, y = ic_id_dataset, color = color)) +
  ggplot2::geom_pointrange(ggplot2::aes(xmin = lower, xmax = upper)) +
  ggplot2::facet_wrap(~cell_type_broad, scales = "free") +
  ggplot2::geom_vline(xintercept = 0) +
  ggplot2::labs(x = "Log odds ratio t2d vs nd") +
  ggplot2::theme(legend.position = "none")

bad_one <- per_dataset |> dplyr::filter(ic_id_dataset == "ic_3", cell_type_broad == "myeloid")
bad_one$fit[[1]] |> glmmTMB::diagnose()

bad_one$fit|> glmmTMB::diagnose()

meta_test <- meta_an |> dplyr::filter(cell_type_broad == "beta") |> 
  dplyr::select(data) |> 
  tidyr::unnest("data")

meta_test2 <- meta::metagen(TE = estimate, 
                            seTE = std.error, 
                            studlab = ic_id_dataset, 
                            data = meta_test, 
                            common = F, sm = "OR")
meta::forest(meta_test2, prediction = T)


# All forest plots --------------------------------------------------------
library(dplyr)
library(tidyr)
library(meta)
library(grid)
library(gridExtra)
cell_types <- unique(meta_an$cell_type_broad)
pdf(width = 20)
lapply(cell_types, function(ct) {
  
  dat <- meta_an |> 
    dplyr::filter(cell_type_broad == ct) |> 
    dplyr::select(data) |> 
    tidyr::unnest("data")
  
  m <- meta::metagen(
    TE      = estimate,
    seTE    = std.error,
    studlab = ic_id_dataset,
    data    = dat,
    common  = FALSE,
    sm      = "OR"
  )
  
  meta::forest(m, prediction = TRUE)
  
  grid::grid.text(
    ct,
    x = 0.5, y = 0.98,
    gp = grid::gpar(fontsize = 14, fontface = "bold")
  )
})
dev.off()
names(forest_grobs) <- cell_types

# combine into one plot (e.g. 2 columns, adjust as needed)
pdf()
forest_grobs
dev.off()
gridExtra::grid.arrange(grobs = forest_grobs, ncol = 1)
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

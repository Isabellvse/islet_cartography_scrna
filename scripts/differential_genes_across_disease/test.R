# Description -------------------------------------------------------------
# Identify differential expressed genes between disease groups for each cell type 

# Setup -------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
base::source(here::here("islet_cartography_scrna/scripts/misc/marker_genes_functions.R"))
set.seed(1000)
iridescent <- khroma::color("iridescent")

base_path <- here::here("islet_cartography_scrna/data/differential_genes_across_disease")
dir.create(base_path, showWarnings = FALSE)
dir.create(paste0(base_path, "/", "nd_t2d"), showWarnings = FALSE)
dir.create(paste0(base_path, "/", "nd_t2d/meta_analysis"), showWarnings = FALSE)
dir.create(paste0(base_path, "/", "nd_t2d/evidence_score"), showWarnings = FALSE)
dir.create(paste0(base_path, "/", "nd_t2d/plots"), showWarnings = FALSE)
dir.create(paste0(base_path, "/", "nd_t2d_norm_counts"), showWarnings = FALSE)
dir.create(paste0(base_path, "/", "nd_t2d_norm_counts/files"), showWarnings = FALSE)
dir.create(paste0(base_path, "/", "nd_t2d_norm_counts/summary_files"), showWarnings = FALSE)
dir.create(paste0(base_path, "/", "nd_t2d_norm_counts"), showWarnings = FALSE)

# Load  -------------------------------------------------------------------
library(DESeq2)
dt <- data.table::fread(
  here::here("islet_cartography_scrna/data/differential_genes_across_disease/nd_t2d/files/beta_counts.csv")
)

mat <- as.matrix(dt, rownames = "sample")   # samples x genes, no column-subsetting overhead
counts <- t(mat)                             # genes x samples
storage.mode(counts) <- "integer"

coldata <- vroom::vroom(here::here("islet_cartography_scrna/data/differential_genes_across_disease/nd_t2d/files/beta_meta.csv"))  |>  
  dplyr::rename(sample = gene_symbol) |> 
  tibble::column_to_rownames("sample")

coldata$disease_hba1c <- factor(coldata$disease_hba1c, levels = c("nd", "t2d"))
coldata$ic_id_dataset <- factor(coldata$ic_id_dataset)
coldata$n_cells_log <- scale(log(coldata$n_cells), center = T, scale = F)
identical(colnames(counts), rownames(coldata))


# Get size factors --------------------------------------------------------
design = ~ ic_id_dataset + n_cells_log + disease_hba1c
dds <- DESeqDataSetFromMatrix(countData = counts, colData = coldata, design = design)
dds <- estimateSizeFactors(dds)
dds <- estimateDispersions(dds)

size_factors <- sizeFactors(dds)
names(size_factors) <- rownames(dds)
dispersions_all <- dispersions(dds)
names(dispersions_all) <- rownames(dds)

gene <- "AKR1B1"

gene_counts <- counts[gene, ]
alpha_g <- dispersions_all[gene]
theta_g <- 1 / alpha_g

df <- coldata %>%
  tibble::rownames_to_column("sample") %>%
  dplyr::mutate(
    count       = as.numeric(gene_counts[sample]),
    size_factor = as.numeric(size_factors[sample])
  )

fit <-     glmmTMB(
  count ~ disease_hba1c + n_cells_log +
    offset(log(size_factor)) +
    diag(1 + disease_hba1c | ic_id_dataset),
  family      = nbinom2(link = "log"),
  dispformula = ~ 1,
  map   = list(betadisp = factor(NA)),
  start = list(betadisp = log(theta_g)),
  data  = df
)

library(broom.mixed)

term <- "disease_hba1ct2d"   # confirm exact name from rownames(summary(fit)$coefficients$cond)

# per-dataset shrunk effects (BLUPs), with CIs
dataset_effects <- tidy(fit, effects = "ran_vals", conf.int = TRUE) %>%
  dplyr::filter(group == "ic_id_dataset", term == !!term) %>%
  dplyr::mutate(
    log2FC = (estimate + fixef(fit)$cond[term]) / log(2),
    lower  = (conf.low  + fixef(fit)$cond[term]) / log(2),
    upper  = (conf.high + fixef(fit)$cond[term]) / log(2),
    label  = level
  )

# pooled fixed effect, for the diamond at the bottom
s <- summary(fit)$coefficients$cond
pooled <- tibble::tibble(
  label  = "Pooled",
  log2FC = s[term, "Estimate"] / log(2),
  lower  = (s[term, "Estimate"] - 1.96 * s[term, "Std. Error"]) / log(2),
  upper  = (s[term, "Estimate"] + 1.96 * s[term, "Std. Error"]) / log(2),
  pval = s[term, 'Pr(>|z|)']
)

plot_df <- dplyr::bind_rows(
  dataset_effects %>% dplyr::select(label, log2FC, lower, upper),
  pooled
) %>%
  dplyr::mutate(label = forcats::fct_reorder(label, log2FC),
                is_pooled = label == "Pooled")

library(ggplot2)

ggplot(plot_df, aes(x = log2FC, y = label, color = is_pooled)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_pointrange(aes(xmin = lower, xmax = upper), size = 0.5) +
  scale_color_manual(values = c("FALSE" = "black", "TRUE" = "firebrick"), guide = "none") +
  labs(x = "log2 fold change (T2D vs ND)", y = NULL,
       title = paste0("Forest plot: ", gene)) +
  theme_minimal()

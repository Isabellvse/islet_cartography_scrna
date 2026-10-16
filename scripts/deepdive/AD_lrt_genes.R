# Description -------------------------------------------------------------
# Find genes associated with pcs

# the change in log2 expected counts for a one-unit increase in the PC score, 
# holding the other covariates (the study-driven PCs) fixed. 
# So log2FoldChange = 0.3 for PC4 means each one-unit increase in PC4 multiplies 
# expected accessibility by 2^0.3
# Each one-unit increase in PC4 multiplies the expected normalized count by about 0.72,

# Set up ------------------------------------------------------------------
base::source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))
set.seed(1000)

base_path <- here::here("islet_cartography_scrna/data/deepdive")
dir.create(paste0(base_path, "/", "files/pc_associated_genes"), showWarnings = FALSE)

adjust = c("PC1", "PC3", "PC5", "PC6", "PC7")
test_pcs = c("PC4", "PC12", "PC15", "PC16", "PC18", "PC21", "PC25", "PC27", "PC28")

# Parallel processing -----------------------------------------------------
future::plan(future::multisession, workers = 20) # use multisession if running in R studio
future::nbrOfWorkers()

# LRT per PC --------------------------------------------------------------
pca_associated_genes(counts_path = paste0(base_path, "/files/beta_pseudobulk_counts.csv"), 
                             meta_path = paste0(base_path, "/files/beta_meta.csv"), 
                             adjust_pc = adjust,
                             test_pc = test_pcs, 
                             cell_type = "beta", 
                             save_path =  paste0(base_path, "/files"))






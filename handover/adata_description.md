# The final atlas object: <kbd>data/anndata/AH_combined.h5ad</kbd>

22 GB on disk; **502,863 cells × 60,656 genes** from 25 datasets and 269 harmonized donors (<kbd>ic_id_donor_overall</kbd>), annotated into 13 broad / 17 fine cell types. **All cells are kept in the object**, so for any donor-level analysis you must first remove the excluded donor × dataset pairs (see §3).

Every <kbd>obs</kbd> column is described in [Meta data description](../data/supplementary_files/meta_data_description.csv).

## 1. Overview of the AnnData object

| Slot | Content |
|---|---|
| **obs** | Contains per-barcode annotations such as sample, donor, disease status, sequencing metadata, and cell annotations. |
| **layers['counts']** | Raw counts. (Counts from full-length transcript protocols have been normalized by gene length (See [AC_normalize_by_gene_length.ipynb](../scripts/prepare_anndata/AC_normalize_by_gene_length.ipynb)).|
| **X** | Log-normalized expression (<kbd>sc.pp.normalize_total(adata, target_sum=1e4)</kbd> + <kbd>sc.pp.log1p(adata)</kbd>). |
| **var** | Contains the gene annotations <kbd>ensembl_id</kbd>, <kbd>gene_symbol</kbd> |
| **obsm['X_latent_1']** | 25-dim integrated embedding from the project's own VAE trained in [AJ_third_pass_integrate.ipynb](../scripts/integrate/AJ_third_pass_integrate.ipynb). <kbd>latent_1</kbd> = the selected configuration of the grid). |
| **obsm['X_umap']** | UMAP computed from <kbd>X_latent_1</kbd>|
| **obsp** | kNN graph from <kbd>X_latent_1</kbd> |
| **uns** | Colour palettes (<kbd>cell_type_colors</kbd>, <kbd>cell_type_broad_colors</kbd>, …), leiden parameters, dendrogram of <kbd>leiden_1.5</kbd> |

## 2. Columns you will use most

| Purpose | Column | Notes |
|---|---|---|
| **Cell type** | <kbd>cell_type_broad</kbd> (13) / <kbd>cell_type</kbd> (17) | Manual annotation of this project. Original study labels: <kbd>study_cell_annotation_harmonized</kbd> |
| **Disease** | **<kbd>disease_hba1c</kbd>** (nd / pre / t2d) | Harmonized disease annotation from studies. non-diabetic donors (nd), which had a hba1c % ≥ 5.7 were marked as prediabetic ("pre") (see [AC_add_cell_type_annotation_to_anndata.ipynb](../scripts/annotate/AC_add_cell_type_annotation_to_anndata.ipynb)). The column <kbd>disease_harmonized</kbd> is the harmonized disease annotation from studies; <kbd>disease</kbd> = Raw disease annotation directly from studies |
| **Sex** | **<kbd>sex_predicted</kbd>** (f / m) | Predicted from sex-specific genes (See [AD_determine_sex_and_clean_adata.ipynb](../scripts/prepare_anndata/AD_determine_sex_and_clean_adata.ipynb)). Sex/gender reported by the studies are in <kbd>sex</kbd> and <kbd>gender</kbd>. |
| **Donor** | **<kbd>ic_id_donor_overall</kbd>** | Same biological donor across datasets gets the same ID |
| **Dataset (batch)** | **<kbd>ic_id_dataset</kbd>** (25) | Use as the dataset/batch covariate. <kbd>ic_id_study</kbd> groups datasets from one study (e.g. HPAP) |
| **Sample** | <kbd>ic_id_platform_adjusted_sample</kbd> | Sample for droplet data; donor-in-dataset for plate data (where each "sample" is one cell) |
| **Donor covariates** | <kbd>age_years</kbd>, <kbd>bmi</kbd>, <kbd>hba_1_c_percent</kbd>, <kbd>sex_predicted</kbd> | |
| **Technical** | <kbd>platform</kbd>, <kbd>cell_nuclei</kbd>, <kbd>count_molecule</kbd>, <kbd>library_prep</kbd>, <kbd>instrument_seq</kbd> | Cells vs nuclei and 3′ vs full-length are mixed in the atlas |
| **QC** | <kbd>n_feature</kbd>, <kbd>n_umi</kbd> / <kbd>n_count</kbd>, <kbd>mitochondrial_fraction</kbd>, <kbd>complexity</kbd> | <kbd>n_umi</kbd> missing for read-based data, <kbd>n_count</kbd> for UMI data |
| **Data status** | <kbd>data_status</kbd> | <kbd>revoked</kbd> (4,260 cells) = samples revoked by data providers (See [AD_determine_sex_and_clean_adata.ipynb](../scripts/prepare_anndata/AD_determine_sex_and_clean_adata.ipynb)). |

Columns starting with <kbd>normalized_…</kbd> and most electrophysiology columns are **Patch-seq only** and are NaN for almost all cells.

## 3. Required filtering for donor-level analyses

**All cells are kept in the AnnData object**, including donors that have been used in multiple datasets (duplicated donors) and cells from donors that have been revoked within a dataset (e.g. a HPAP donor used for 10X and patch-seq, the cells used for 10X were revoked due to labelling issues, but those used for patch-seq were not mislabelled). For any analysis where donors are the unit (pseudobulk DE, proportions, meta-analysis), remove
the donor × dataset pairs listed in:

- [Excluded donors](../data/supplementary_files/excluded_donors.csv): This file contains both duplicated donors **+** revoked samples (donor + dataset). Use this one for donor level analysis.
- [Duplicated donors](../data/supplementary_files/duplicated_donors.csv) is the same list without the revoked samples; this was used for finding marker genes for each cell type, as we compare between cell types.

Remove by the **pair** (<kbd>ic_id_donor_overall</kbd>, <kbd>ic_id_dataset</kbd>), not by donor alone: the donor stays in its other dataset. 

Which donor + dataset to keep from donors used in multiple datasets (duplicated), was chosen by preferring samples from 10X genomics methods, otherwise the method that had the most cells. 
(See [AD_find_duplicated_donors_and_donors_to_exclude.R](../scripts/annotate/AD_find_duplicated_donors_and_donors_to_exclude.R))

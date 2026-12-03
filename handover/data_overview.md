# Data: how it is organized

Every data folder and file, with size, the script that made it and whether to keep it, is listed in [data_overview.csv](data_overview.csv). This file explains the structure. For new analyses you normally only need `data/anndata/AH_combined.h5ad` and `data/supplementary_files/`.

## Where the data lives

The data is **not in git**. It only exists in `/work/islet_cartography_scrna/`:

| Folder | Contents |
|---|---|
| `data_raw/` | Raw metadata files from the original studies and download lists |
| `data/` | Everything produced by the scripts |
| `genome_files/`, `scripts/hg38/`, `whitelist/` | Genome annotation, STAR index and 10x barcode whitelists used for alignment |
| `scrna_cartography*/`, `r_library/` | Conda environments and the R library (specs in `practical_info/`) |

**Most folders in `data/` have the same name as the script folder that made them** (e.g. `scripts/annotate/` → `data/annotate/`). See [scripts_overview.md](scripts_overview.md) for the folders and pipeline order.

## The AnnData objects

All in `data/anndata/`, named in the order they were made. **You should only need `AH_combined.h5ad`.**

| Object | Made by | What changed |
|---|---|---|
| `A_combined.h5ad` | `prepare_anndata/AC` | All datasets combined; gene-length normalized |
| `AB_combined.h5ad` | `prepare_anndata/AD` | + predicted sex and revoked flag |
| `AC_combined.h5ad` | `integrate/AE` | + second-pass integration embeddings |
| `AD_combined.h5ad` | `integrate/AG` | Only the chosen second-pass embedding kept |
| `AE_combined.h5ad` | `quality_control_per_cluster/AF` | After per-cluster QC (low-quality cells and doublets removed) |
| `AF_combined.h5ad` | `integrate/AJ` | + third-pass embeddings |
| `AG_combined.h5ad` | `integrate/AM`, `annotate/AA` | + neighbors, UMAP and leiden clusters |
| **`AH_combined.h5ad`** | `annotate/AC` | **Final atlas** with cell type annotation. Use this one |

`data/anndata/raw/` has one object per dataset before combining; `data/anndata/preprocess/` the same with read-based datasets gene-length normalized (can be deleted, see the CSV).

## The `keep` column in the CSV

`yes` (keep), `optional` (can be deleted if space is needed), `TODO` (not decided yet), or empty (not assessed). In `produced_by`, `annotate/AC` means `scripts/annotate/AC_….ipynb`.

## Things to be aware of

- **Some folders are very large.** `data/integrate/` (125 GB) and `data/scdrs/` (26 GB, mostly downloadable reference data)
  take up most of the space.
- **Intermediate objects are kept until the paper is accepted.** `data/anndata/A_`…`AG_combined.h5ad`
  and `data/integrate/first_pass/` (~285 GB) are kept in case reviewers ask for reanalysis;
  after acceptance they can be deleted (`keep` = `optional` in the CSV). Always keep
  `data/anndata/raw/`, `data/integrate/files/`, `data/integrate/second_pass/` and
  `data/integrate/third_pass/`: paper outputs are built from them, and the third-pass
  model is the only way to reproduce `X_latent_1` exactly.
- **Copies of the donor lists:** `data/excluded_donors.csv` and `data/duplicated_donors.csv`
  are the originals made by [AD_find_duplicated_donors_and_donors_to_exclude.R](../scripts/annotate/AD_find_duplicated_donors_and_donors_to_exclude.R), and can be found in the `data/` folder. 
- **Old files in `data/`:** `AB_combined_metadata.csv`, `post_qc_metadata.csv`,
  `binary_markers_*.csv`, `global_study_variance.csv`, `blood_and_bmi_statistical_test.csv`
  and `overview_of_data.xlsx` come from older versions of the analysis. Use
  `data/supplementary_files/meta_data.csv` instead.
- **Unfinished analyses:** the results in the `exploration_unfinished` folders are not
  final.

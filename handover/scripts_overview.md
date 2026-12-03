# Scripts: how they are organized

Every script, with purpose, inputs, outputs and status, is listed in [scripts_overview.csv](scripts_overview.csv). This file explains the structure. You do **not** need to read or rerun these scripts to use the final atlas.

## Folders

One folder per step, named as in the pipeline diagram in [README.md](README.md):

| Stage | Folders (in pipeline order) |
|---|---|
| Preprocessing | `generate_wget` → `download_alignment` (one subfolder per dataset, 25 in total) → `strandedness` → `meta_data` → `quality_control` → `prepare_anndata` |
| Integration | `integrate` (1st + 2nd pass) → `quality_control_per_cluster` → `integrate` (3rd pass) |
| Annotation | `annotate` |
| Paper outputs | `marker_genes`, `cell_type_proportions`, `meta_data_overview`, `figures`, `supplementary_files` |
| Unfinished exploration | `differential_genes_across_disease`, `cell_type_prioritization`, `disease_relevance`, `scdrs` (GWAS gene sets for disease_relevance) (see [open_analyses.md](open_analyses.md)) |
| Helpers | `misc` (shared functions), `hg38` (reference genome index used for alignment) |

`integrate/` is used twice: `AA`–`AI` run before `quality_control_per_cluster/`, `AJ`–`AM` (3rd pass) after it. The `step` column in the CSV gives the global order.

## Naming and status

- **`AA_`, `AB_`, `AC_` … prefixes give the run order** within a folder. AnnData objects follow the same idea (`A_combined` → … → `AH_combined`).
- Scripts without a prefix (`marker_genes/`, `figures/`, `supplementary_files/`) can run independently once their inputs exist. `table_<name>.R` makes `supplementary_table_<name>.csv`.
- `.ipynb` = Python (scanpy / scvi-tools); `.R` = statistics, QC, tables and plots; `.sh` = cluster jobs.
- **Status in the CSV:** `final` = used for the atlas or paper outputs; `unfinished` = started, not finished (a starting point, not results).

## Shared code and paths

- **R:** scripts start with `source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))`. This sets the R library to `r_library/` and loads `package_load.R`, `functions.R`, `misc.R` and `marker_genes_functions.R` (DESeq2 result loading, meta-analysis with `meta::metagen`, forest plots: the core of all meta-analyses).
- **Python:** notebooks run `sys.path.append(str(here('scripts/misc')))` and import `my_anndata` (AnnData helpers) and `misc` (directories, snake_case).
- **Paths:** R's `here()` root is the folder *above* the repo, so your clone must be in a folder called `islet_cartography_scrna`. Python's `here()` root is the repo itself.

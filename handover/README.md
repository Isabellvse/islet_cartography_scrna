# Islet Cartography scRNA-seq — handover (START HERE)

:warning: if you are viewing this on github, you might **not** be able to access all files such as methods and figures, as these are only available on ucloud.

**In short:** all preprocessing is finished. The final, annotated atlas <kbd>data/anndata/AH_combined.h5ad</kbd> is ready to use, and you can start biological analyses **without reading or rerunning any preprocessing scripts**. Figure 1, Supplementary Figure 1, the supplementary tables and the methods are done. Three biological analyses were started but not finished.

**Read first:** this README → [adata_description.md](adata_description.md) → [methods.pdf](../data/paper_text/methods.pdf) → [Figure 1](../data/figures/figure_1/figure_1.pdf) and [Supplementary Figure 1](../data/figures/supplementary_figure_1/supplementary_figure_1.pdf). Everything else is reference, to look up when needed.

*All paths are relative to the shared project folder `/work/islet_cartography_scrna/`. The data is only there, not in git.*

## Quick start

1. **Code:** fork `https://github.com/Isabellvse/islet_cartography_scrna` and clone it into a folder named `islet_cartography_scrna` (R scripts find files relative to the folder *above* the repo, see [scripts_overview.md](scripts_overview.md)).
2. **Environment:** Python `/work/islet_cartography_scrna/scrna_cartography_deseq` ([spec](../practical_info/scrna_cartography_deseq2.yml)); R packages in `r_library/`, loaded by `source(here::here("islet_cartography_scrna/scripts/misc/set_up.R"))`.
3. **Load the atlas and remove excluded donors** (required for any donor-level analysis):

   ```python
   import anndata as ad, pandas as pd

   adata = ad.read_h5ad("data/anndata/AH_combined.h5ad", backed="r")   # 22 GB: open in backed mode
   excl = pd.read_csv("data/supplementary_files/excluded_donors.csv", sep="\t")

   key  = adata.obs["ic_id_donor_overall"].astype(str) + "__" + adata.obs["ic_id_dataset"].astype(str)
   drop = set(excl["ic_id_donor_overall"].astype(str) + "__" + excl["ic_id_dataset"].astype(str))
   keep = ~key.isin(drop)                                                # removes 5,342 cells (23 donor × dataset pairs)

   beta = adata[keep & (adata.obs["cell_type"] == "beta")].to_memory()   # subset before loading into memory
   ```

4. **Main columns:** `cell_type` (17) / `cell_type_broad` (13), `disease_hba1c` (nd / pre / t2d), `sex_predicted`, `ic_id_donor_overall` (donor), `ic_id_dataset` (dataset / batch). Raw counts in `layers["counts"]`, log-normalized values in `X`.
5. **Only need metadata?** Use [meta_data.csv](../data/supplementary_files/meta_data.csv) instead of loading the object.
6. **New work** goes in `scripts/<your_analysis>/` and `data/<your_analysis>/`.

## Where things are

| You want… | Go to |
|---|---|
| What is in the atlas, which columns and filters to use | [adata_description.md](adata_description.md) |
| Cell-level metadata, and a description of every column | [meta_data.csv](../data/supplementary_files/meta_data.csv), [meta_data_description.csv](../data/supplementary_files/meta_data_description.csv) |
| Donors to remove for donor-level analyses | [excluded_donors.csv](../data/supplementary_files/excluded_donors.csv) |
| Donor metadata, dataset overview, marker genes, software versions, … | `/data/supplementary_files/tables` (see dection Paper below) |
| Methods, figures and supplementary files | See section Paper below |
| How the data folders are organized / every data folder | [data_overview.md](data_overview.md) / [data_overview.csv](data_overview.csv) |
| How the scripts are organized / every script | [scripts_overview.md](scripts_overview.md) / [scripts_overview.csv](scripts_overview.csv) |
| Unfinished analyses: what was done, what was learned, how to continue | [open_analyses.md](open_analyses.md) |

## Paper

- **Methods:** [methods.docx](../data/paper_text/methods.docx) or [methods.pdf](../data/paper_text/methods.pdf). 
- **Figures:** [data/figures/](../data/figures), one folder per figure (made by `scripts/figures/<figure>.R`). Each folder has the PDF, one source-data CSV per panel, and a `*_manifest.csv` mapping panel → source-data file → script.
- **Supplementary tables:** `data/supplementary_files/tables/`, 23 tables. Each `supplementary_table_<name>.csv` is made by `scripts/supplementary_files/table_<name>.R`. Topics: data and metadata, QC, integration, annotation, marker genes, cell type proportions, DE ND vs T2D, software versions.
- **Other supplementary files** (to be published with the paper): `data/supplementary_files/`: cell metadata and its description, canonical marker gene sets, and the donor lists.
- **Intermediate objects (about 285 GB) are kept on purpose:** `data/anndata/A_`…`AG_combined.h5ad` and `data/integrate/first_pass/`. Keep them until the paper is accepted, in case reviewers ask for analyses to be rerun; after that they can be deleted. Details and what must always be kept: [data_overview.md](data_overview.md).

## Pipeline at a glance

Folder names in the boxes are the script folders in `scripts/` (and, the output folders in `data/`).

```mermaid
flowchart TD
    subgraph row1 ["1. Preprocessing"]
        direction LR
        A["download_alignment<br/><i>STARsolo</i>"] --> B["meta_data<br/><i>harmonize</i>"]
        B --> C["quality_control<br/><i>per-sample</i>"]
        C --> D["prepare_anndata<br/><i>sex prediction, revoked flag</i>"]
        D --> O1[("A_combined<br/>→ AB_combined")]:::obj
    end

    subgraph row2 ["2. Integration"]
        direction LR
        E["integrate<br/><i>1st/2nd pass, choose model</i>"] --> O2[("AC_combined<br/>→ AD_combined")]:::obj
        O2 --> F["quality_control_per_cluster"]
        F --> O3[("AE_combined")]:::obj
        O3 --> G["integrate<br/><i>3rd pass, own VAE</i>"]
        G --> O4[("AF_combined<br/>→ AG_combined")]:::obj
    end

    subgraph row3 ["3. Annotation & outputs"]
        direction LR
        H["annotate"] --> O5[("AH_combined.h5ad<br/><b>FINAL</b>")]:::final
        O5 --> J["marker_genes"]
        O5 --> K["cell_type_proportions"]
        O5 --> L["figures"]
        O5 --> M["supplementary_files"]
    end

    subgraph legend ["Legend"]
        direction LR
        L1["Processing step /\nName of script folder"]
        L2[("Intermediate\nAnnData object")]:::obj
        L3[("Final\natlas object")]:::final
        L1 ~~~ L2
        L2 ~~~ L3
    end

    row1 --> row2
    row2 --> row3
    row3 ~~~ legend

    classDef obj fill:#e3f2fd,stroke:#1e88e5,color:#0d3c61
    classDef final fill:#c8e6c9,stroke:#2e7d32,stroke-width:2px,color:#1b4d1f
```

*Rectangles: processing steps (script folder). Cylinders: the AnnData objects they produce, in order of generation. Green: the final atlas.*

## Open analyses

| Analysis | State |
|---|---|
| DE ND vs T2D (pseudobulk DESeq2 per dataset + meta-analysis) | Main analysis run; interpretation open |
| Cell type prioritization (Augur) | Run; donor filtering and statistics open |
| Disease relevance (scDRS, PoPS gene sets) | Exploratory; no clear signal so far |

Details, what was learned and suggestions for how to continue: [open_analyses.md](open_analyses.md).

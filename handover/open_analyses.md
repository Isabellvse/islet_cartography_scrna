# Open / unfinished analyses

Three analyses were started but not finished. Read the section for an analysis only if you plan to continue it. Script status is also in the `status` column of [scripts_overview.csv](scripts_overview.csv).

| Analysis | Scripts | Results | State |
|---|---|---|---|
|**DE ND vs T2D** | `scripts/differential_genes_across_disease/` | `data/differential_genes_across_disease/`, supp. tables `*differential_expression_nd_t2d*` | Main analysis run; interpretation open |
| **Cell type prioritization** (Augur) | `scripts/cell_type_prioritization/` | `data/cell_type_prioritization/` | Run; donor filtering and statistics open |
| **Disease relevance** (scDRS, PoPS gene sets) | `scripts/disease_relevance/`, `scripts/scdrs/` | `data/disease_relevance/`, `data/scdrs/` | Exploratory; no clear signal so far |

## 1. DE ND vs T2D

**Done**
- Per cell type and dataset: pseudobulk DESeq2, T2D vs ND (`disease_hba1c`), in [nd_t2d_per_dataset.ipynb](../scripts/differential_genes_across_disease/nd_t2d_per_dataset.ipynb).
  - Prediabetic donors and excluded donors are removed.
  - Design: `~ disease_hba1c + sex_predicted + log_ncells_c`.
  - Minimum 20 cells per pseudobulk sample and 3 donors per group.
- Random-effects meta-analysis across datasets (DerSimonian-Laird) and leave-one-out, in [nd_t2d_per_dataset.R](../scripts/differential_genes_across_disease/nd_t2d_per_dataset.R)).
- Results are in the supplementary tables `supplementary_table_differential_expression_nd_t2d_per_dataset.csv`, `_meta_analysis.csv` and `_leave_one_out.csv`.
- At FDR < 0.05, most hits are in beta cells (297 genes), a few in alpha cells (12), and almost none in other cell types.

**Exploratory**
- Beta-cell forest plots and GSEA ([nd_t2d_per_dataset_beta.R](../scripts/differential_genes_across_disease/nd_t2d_per_dataset_beta.R)).
- Diagnostics of p-value distributions, dispersion and agreement between datasets ([nd_t2d_per_dataset_correlation.R](../scripts/differential_genes_across_disease/nd_t2d_per_dataset_correlation.R)).

**Open**
- Interpret the results.
- Determine how to define significant genes

**What was learned:** For beta-cells we are able to capture genes that are significant differently expressed, that agree between many datasets. Such as PPP1R1A which is a MAFA target gene. However, for other cell types, we do not capture any DE's following meta-analysis, which might be due to low power as many datasets do not agree. We have discussed if we have been too strict when we filter genes in the meta analysis. I think it could be worth looking into which settings are good for meta analysis when you have very few datasets, as DerSimonian-Laird inverse-variance might not be good when you have few datasets. Try running with Restricted Maximum Likelihood (REML) or Paule-Mandel estimators with Hartung-Knapp-Sidik-Jonkman confidence intervals, but ensure that you can capture warnings as in many cases REML does not converge. 

## 2. Cell type prioritization (Augur)

**Done**
- Augur (random forest, pertpy) per dataset, for all disease contrasts present (nd vs pre, nd vs t2d, pre vs t2d), in `AA_augur.ipynb`.
- Per dataset, cell types are ranked by AUC, the ranks are min-max scaled and then averaged across datasets, with plots for nd vs pre and nd vs t2d (`AB_meta_analysis.R`).

**Open**
- Donors are removed with `duplicated_donors.csv`, not `excluded_donors.csv`, so revoked samples are still included.
- Augur classifies cells, so donor effects within a dataset can inflate AUCs??. We could consider subsampling per donor or a donor-level permutation.
- No statistical test across datasets yet.

**How to read the plots** (`data/cell_type_prioritization/plot/mean_augur_score_nd_t2d.pdf` and `mean_augur_score_nd_pre.pdf`)
- Augur trains a classifier per cell type to predict disease label from expression; the cross-validated AUC (0.5 = no separation, 1 = perfect) measures how much a cell type changes with disease.
- Within each dataset, cell types are ranked by AUC and the ranks scaled to 0–1 (1 = most separable cell type in that dataset). Only cell types present in more than 4 datasets are shown.
- Grey dots: scaled rank per dataset. Filled circle: mean rank (fill colour = number of datasets). Error bar: mean ± 1 SD. Red open circle: median rank. Cell types are sorted by mean rank, highest at the top. `pre_vs_t2d` was computed but not plotted.

**What was learned**
- No cell type is consistently prioritized across datasets.
- **nd vs T2D:** acinar, alpha and beta have the highest mean ranks (about 0.58–0.65) and delta the lowest (about 0.3), but the spread is large: for alpha and beta the per-dataset ranks span the full 0–1 range.
- **nd vs pre:** stellate (activated and quiescent) and endothelial rank highest (about 0.65–0.7) and alpha and mast lowest; stellate_activated is the most consistent signal in either plot.
- Raw AUCs are modest (median about 0.62 in both contrasts). The few very high AUCs (up to about 0.99–1.0) are probably driven by donor differences in datasets with few donors per group (see Open above).
- Possible next steps: run Augur at donor level or subsample equal cells per donor; add a permutation test (shuffle disease labels between donors); meta-analyse the AUCs themselves instead of ranks. Or maybe try to run it per donor?

## 3. Disease relevance (scDRS)

*I would start over and look more into the PoPs genes*

**Summary**

We have looked at which cell types are enriched for genetic risk of T2D and related metabolic traits in several ways:
- scDRS on metacells (per donor and per sample)
- gene sets from GWAS summary statistics (MAGMA), with different gene set sizes (100–1,000 genes)
- PoPS gene sets
- Gabija's T1D/T2D gene sets

None of these gave a clear or robust signal.

The idea we are currently considering is to use PoPS gene sets using the Pops score as weight with scDRS run per dataset on single cells, as done in `scripts/disease_relevance/`. This is only an initial test. No further time has been spent on it, and the results have not been examined.

**What is there**
- `AA_prepare_gene_sets.R`: gene sets from high-confidence PoPS genes for metabolic traits and height, weighted and unweighted.
- `AB_disease_scores.ipynb`: scDRS per dataset on single cells, with donor as covariate. Group-level results per `cell_type`, `cell_type_disease` and `cell_type_donor` are in `data/disease_relevance/files/<dataset>/`.
- `scripts/scdrs/prepare_gene_sets.ipynb` (optional): builds gene sets from GWAS summary statistics. if you want to use this you need to install that package gwaslab, and the MAGMA binary in `/work/islet_cartography_scrna/MAGMA`.

**Suggestions for moving forward**
1. **Look into the PoPS gene sets first.**
   - Which traits are relevant: T2D, but also glycaemic traits such as fasting glucose, fasting insulin and HbA1c, if available.
   - How many genes each set has, and how many of them are expressed in islets.
   - Whether weighted or unweighted sets make more sense.
2. **Make the gene set selection reproducible.** Create the final `.gs` file in `AA_prepare_gene_sets.R` instead of by hand.
3. **Rerun scDRS per dataset:**
   - with `excluded_donors.csv`
   - after fixing the failing datasets (`ic_10`, `ic_11`, `ic_4`)
4. **Include controls.** Use a negative-control trait (e.g. height) and a positive control where an islet signal is expected, to check that the method picks up known biology.
5. **Combine results across datasets.** Meta-analyse the group-level scDRS z-scores per cell type across datasets, in the same way as the other analyses in this project, instead of interpreting single datasets.

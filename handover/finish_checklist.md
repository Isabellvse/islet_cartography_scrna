# Checklist to finish the handover (for the person leaving)

## Fill the TODOs in this folder
- [ ] `grep -rn TODO handover/` and resolve each one
- [x] `adata_description.md`: normalization target sum for `X`; selected VAE config / covariates for `X_latent_1`
- [x] `scripts_overview.csv`: which `differential_genes_across_disease` scripts are current vs superseded
- [x] `open_analyses.md`: for each open analysis, one or two lines on what was done, what was learned, what did not work, and what you would do next
- [x] `data_overview.csv`: `keep` column; describe `data/magma/`, `data/anndata/preprocess/`
- [x] Recommended environment for working with `AH_combined.h5ad`
- [ ] Contacts (add as a new section at the end of `README.md`)

## Paper
- [ ] Figure legends: Figure 1 and Supplementary Figure 1
- [x] Update headers of `table_differential_expression_nd_t2d.R` and `table_quality_control_thresholds.R` (they still say "not run yet")
- [ ] Methods as .pdf
- [ ] upload both methods pdf and doc version to ucloud
- [ ] review methods section

## Git
- [ ] Review all deleted scripts in `git status` (abundance/, deepdive/, differential_abundance/, paper_figures/, AF_marker_genes_deseq2_cell_type_unique_donor.ipynb): intended deletions?
- [ ] Commit modified + new scripts and `handover/`
- [x] Decide about scratch files (`test.R`, `nd_t2d_test.ipynb`): delete or keep as scratch
- [ ] Push; tag the state, e.g. `git tag v1.0-handover && git push --tags`
- [ ] Successor forks the repo; consider making them collaborator / transferring ownership

## Data and access
- [ ] Confirm the successor has read access to `/work/islet_cartography_scrna/` and how long storage lasts
- [x] Intermediate objects (`data/anndata/A_`…`AG_`, `data/integrate/first_pass/`, ~285 GB): kept until the paper is accepted; marked `optional` in `data_overview.csv` so the successor can delete them afterwards

## Last check
- [ ] Ask the successor to read `handover/README.md` and load the object while you are still around

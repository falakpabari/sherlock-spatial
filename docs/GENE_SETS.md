# Reference gene sets (paper step 2)

Date: 2026-12-19. Script: scripts/gene_sets_reference.py. Output: results/gene_sets_reference.csv (columns tissue, gene, prior_set, reference_set, reference_independent, reference, max_focal_mean, max_other_mean, diff) and results/gene_sets_gbm_contingency_xenium_window.csv.
Gene sets committed before any model sees them. Commit hash of this table and script: b875a12cd565e89bdbb8788b6b114e22ac7631b1

## Rule (one rule, both tissues)
Per gene, per cell type, trimmed mean of log-normalized expression. Focal marker if (max focal-type mean) - (max other-type mean) >= 1.0 log2 (2-fold); other-type marker is the mirror (<= -1.0); else neither.
Trim: owner-specified central 50% (25% cut each tail), scipy trim_mean(x, 0.25). The Allen file is precomputed by Allen; its exact trim fraction could NOT be verified from Allen documentation (forum says only "trimmed_means computed per cluster on log2(CPM+1)"). GBM means use 0.25 as specified.

## Cortex (independent reference)
Allen SEA-AD human MTG 10x reference, file trimmed_means.csv, 23,996,905 bytes, last-modified 2025-10-06, sha256 e6355e0ed385a5b75a7fae15d80a0d1e6dbec5dec21c881d86f019cbd8d5e6d0.
URL: https://allen-brain-map-cms-802451596237-us-west-2.s3.amazonaws.com/SEA-AD/trimmed_means.csv
Focal = neuron subclasses (supertype means averaged to subclass); other = Astro, Oligo, OPC, Endo, VLMC, Micro.PVM. Panel 140 genes.
Sizes new (focal/other/neither) 91/24/25; old data-driven rule 56/70/14; first reference split 91/24/25 (identical, reproduced exactly). Old vs new: focal-focal 53, other-other 24, old other -> new focal 25.

## GBM
Authors' split: 63 myeloid-state / 285 other (results/myeloid_state_63_genes.csv, spillover_285_genes.csv), 348 genes.
Independent reference NOT obtained:
- Matched Sonpatki scRNA (4 patients, 19,639 cells, 11 subtypes) is myeloid only (microglia, macrophage, monocyte, DC, granulocyte); no non-myeloid types, so no "other" side.
- GBmap (CELLxGENE): core 8.1 GB, extended 11.2 GB h5ad; no small average-expression table found. Not downloaded (limit).
- Sonpatki Zenodo: Xenium archives 1.3 to 13 GB; source data 236 MB; not downloaded.
Fallback, labeled NOT independent: per-type trimmed means from the 2,000-cell all-cell-type SNU21 Xenium window (notebook_data/snu21/window_*). Focal = microglia + myeloid (458 cells); other = oligodendrocyte, neoplastic, neurons, astrocyte, endothelial, OPC, pericytes, lymphoid (fibroblast, 11 cells, dropped). One section, one patient, same data family as modeled data; labels come from the authors, so agreement with the authors' split is partly circular. 347 of 348 genes present (CEACAM8 missing from the shared panel).
Window split (focal/other/neither): 31/165/151.

| authors \ window | focal | other | neither |
|---|---|---|---|
| myeloid-state 63 | 29 | 8 | 26 |
| other 285 | 2 | 157 | 125 |
(CEACAM8 in authors' other, absent.) Recovered 29 of 63 authors' myeloid-state genes; Jaccard of focal sets 0.446; Cohen kappa focal vs not 0.565.

## Open questions for Lingting
1. Accept the Xenium-window fallback as the GBM "independent" split (it is not independent), or require GBmap (needs a ~8 GB download, or someone with a pre-computed type-mean table)?
2. Trim 0.25 for GBM vs unverified Allen trim; and whether 1.0 log2 on log1p-normalized Xenium counts (sparse, many zero trimmed means) is meaningful, given most genes have trimmed mean 0.
3. Are granulocytes focal or other? Treated as outside this fallback (window has no granulocyte type).

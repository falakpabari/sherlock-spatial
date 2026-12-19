# Reference gene sets (paper step 2)

Dates: 2026-12-19 (first version), 2026-12-19 (revision with owner decisions). Script: scripts/gene_sets_reference.py. Output: results/gene_sets_reference.csv (columns tissue, gene, prior_set, ref_source, rule_a_threshold_set, rule_b_rank_set, max_focal_mean, max_other_mean, diff) and results/gene_sets_gbm_contingency_xenium_window_exploratory.csv.
Gene sets committed before any model sees them (no model runs in this step).
Commits: first version b875a12cd565e89bdbb8788b6b114e22ac7631b1 (hash note ef96c7896f9c4e6e0438b9208668846f8e971e3b); revision (two rules, relabeling): 39727c047ca3e9e8c52c68092de8ac48b2842f1c (2026-12-19).

## Two rules (no tuning of threshold or trim)
Trimmed mean per gene per type of log-normalized expression: scipy trim_mean(x, 0.25), the central 50% of cells (25% cut each tail). The Allen file is precomputed by Allen; its exact trim fraction was NOT verifiable from Allen documentation.
- Rule A (threshold): focal marker if (max focal-type mean) - (max other-type mean) >= 1.0 log2; other-type marker is the mirror (<= -1.0); else neither.
- Rule B (rank): for each type, the 10 panel genes with the largest (that type's mean minus the max over the opposite-side types). Focal set = union of the focal types' lists; other set = union of the other-side types' lists; genes in both dropped (none occurred). "Other types" is read as the opposite side (the same contrast as rule A); the literal alternative (all other types incl. same side) was not run.
Which rule to adopt is for Lingting; not decided here.

## Cortex (external reference)
Allen SEA-AD human MTG 10x reference, trimmed_means.csv, 23,996,905 bytes, last-modified 2025-10-06, sha256 e6355e0ed385a5b75a7fae15d80a0d1e6dbec5dec21c881d86f019cbd8d5e6d0.
URL: https://allen-brain-map-cms-802451596237-us-west-2.s3.amazonaws.com/SEA-AD/trimmed_means.csv
Focal = 18 neuronal subclasses (excitatory + inhibitory; supertype means averaged to subclass); other = Astro, Oligo, OPC, Endo, VLMC, Micro.PVM. Panel 140 genes.
Sizes (focal/other/neither): rule A 91/24/25 (old data-driven rule 56/70/14; first reference split 91/24/25, reproduced). Rule B 35/33/72.
A vs B: focal overlap 35 (all of B inside A; Jaccard 0.385); other overlap 24 (A inside B; Jaccard 0.727); 9 genes neither in A but other in B.
Old vs A: focal-focal 53, other-other 24, old other -> A focal 25. Old vs B: focal-focal 30, other-other 32.

## GBM
Primary split: the authors' 63 myeloid-state / 285 other (results/myeloid_state_63_genes.csv, spillover_285_genes.csv), 348 genes; designed from outside knowledge. It stays the primary GBM split.

### Reference splits attempted
1. Matched Sonpatki scRNA (4 patients, 19,639 cells, 11 subtypes): myeloid only (microglia, macrophage, monocyte, DC, granulocyte). No non-myeloid side; unusable.
2. GBmap via CELLxGENE Census: NOT produced (see scoping below).
3. xenium_window_exploratory (EXPLORATORY ONLY): per-type trimmed means from the 2,000-cell all-cell-type SNU21 Xenium window (notebook_data/snu21/window_*); focal = microglia + myeloid (458 cells); other = oligodendrocyte, neoplastic, neurons, astrocyte, endothelial, OPC, pericytes, lymphoid (fibroblast, 11 cells, dropped). One section of the data being modeled with the authors' labels, so agreement with the authors' split is partly circular. 347 of 348 genes scored (CEACAM8 not in the shared panel).
Sizes (focal/other/neither): rule A 31/165/151; rule B 15/69/263. A vs B: focal overlap 15 (Jaccard 0.484), other overlap 69 (Jaccard 0.418).

Authors vs xenium_window_exploratory:
| rule A: authors \ window | focal | other | neither |
|---|---|---|---|
| myeloid-state 63 | 29 | 8 | 26 |
| other 285 (284 scored) | 2 | 157 | 125 |
Rule A: 29 of 63 recovered, Jaccard of focal sets 0.446, kappa (focal vs not) 0.565.
| rule B: authors \ window | focal | other | neither |
|---|---|---|---|
| myeloid-state 63 | 15 | 4 | 44 |
| other 285 (284 scored) | 0 | 65 | 219 |
Rule B: 15 of 63 recovered, Jaccard 0.238, kappa 0.339.

### GBmap Census scoping (stopped, per the 100 MB rule)
- Install: tiledbsoma 2.3.0 wheel 27 MB, cellxgene_census and somacore tiny; with pyarrow 20, shapely etc. the scratch target was about 214 MB (under 400 MB); deleted afterwards. A full `pip install cellxgene_census` would pull scanpy and others (not done).
- Census release 2025-11-08 opens in 9 s and has GBmap: core dataset c888b684-6c51-431f-972a-6c963044cef0 (338,564 cells), extended 56c4912d-2bae-4b64-98f2-af8a84389208 (1,135,677 cells); with is_primary_data about 1.09M unique cells. 346 of the 347 panel genes (CCL3L1 and METTL7B absent from the Census var, IL3RA duplicated; some of this is in the shared 347 list).
- Obs read (7 columns, 1.47M rows) was small. X read of ONE gene (CD68) on the first 2,000 cells exceeded 100 MB (cap hit at 100.2 MB, 130 s, not finished); an earlier uncapped probe of 5,000 cells ran about 6 min at roughly 0.85 MB/s before I killed it (up to about 250 MB, above the cap; my miss). Census X tiles are sparse blocks across many genes, so gene-restricted reads over 1.09M cells would be many GB. Stopped; no GBmap split computed, no silent fallback.
- Census cell_type labels in GBmap (Cell Ontology, coarse): malignant cell, macrophage, microglial cell, mature T cell, oligodendrocyte, monocyte, OPC, dendritic cell, mural cell, radial glial cell, endothelial cell, neuron, NK cell, neutrophil, B cell, plasma cell, mast cell, astrocyte. Granulocyte-like labels: neutrophil (5,117 cells) and mast cell (1,189); no label named "granulocyte". GBmap author fine labels (e.g. macrophage subtypes) are not in Census obs.
- Alternatives needing owner call: download the 8.1 GB core h5ad (over the 500 MB never-limit, not allowed), or ask for a pre-computed per-type mean table from the GBmap authors.

## Open questions for Lingting
1. Rule A (threshold) or rule B (rank): which to adopt for both tissues? They differ a lot (cortex focal 91 vs 35).
2. Granulocytes (unresolved): the matched scRNA and Xenium have a Granulocyte type; GBmap has neutrophil and mast cell. Focal (myeloid-state) or other? Neither rule was run on them in any GBM split (the window has no granulocyte type); a GBmap split would need this decision.
3. Is the exploratory Xenium-window split worth keeping in the paper, given it is not an external reference? And how to get a GBmap type-mean table (blocked on size)?
4. Allen trim fraction is unverified; GBM uses 0.25.

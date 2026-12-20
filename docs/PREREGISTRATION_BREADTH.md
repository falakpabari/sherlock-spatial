# Preregistration (breadth suite): does the four-part pattern hold across five datasets and tissues?

Date: 2026-12-20. Written and committed before any breadth-suite model run. Author: Falak Pabari. The commit hash of this file is recorded in the first results file of the suite (a file cannot contain its own hash). Companion files: results/breadth_scoping/ (scoping and inspection), docs/GENE_SETS.md (references), results/breadth_reference/ (candidate maps and license copy; the reference tables are not committed, Amendment A5). Amended 2026-12-20: see the Amendment at the end, which governs where it differs.

## Purpose
Test, in the same way in five datasets, a four-part pattern first seen in glioblastoma (GBM) and SEA-AD cortex:
1. Contact-scale signal within a sample: a cell's expression predicts which cell types sit next to it.
2. District-scale loss across samples: that prediction loses a large part of its score when the held-out unit is a whole new sample.
3. Additive within a few percent: predicting neighbor-induced expression change from neighbor-type fractions is explained by the additive model; squares and pairwise products add under 0.03 of the ceiling or a null explains the gain.
4. No transferable interaction: the pairwise (interaction) gain does not carry over to a held-out sample.
Each part gets a numeric decision rule below, per dataset, fixed before any run. The result is reported per tissue with the numbers and no framing. Panels differ (140, 366, 960, about 1,000 and 188 genes), so claims are per tissue, never pooled.

## Status: exploratory
Not independent of earlier work. SEA-AD MTG results (exploratory LODO gain +0.0141 in 23 of 27 donors, shuffled +0.0041, net about +0.010; direction A: first 5 donors only, within 0.301 on 684,807 neurons over 27 donors, LODO 0.181, loss 13.9 points) and the GBM and NSCLC (myeloid focal) 4480 results were seen before this design. The Zenodo 16703438 confirmatory already ran (docs/PREREGISTRATION_CONFIRMATORY.md; PASS on its own rule: gain positive in 7 of 8 donors, net +0.0034; permuted-expression null +0.0038 against a real gain of +0.0036; within-donor positive in 0 of 8). That PASS stands as a record under its own rule. The breadth table scores EVERY dataset, Zenodo included, under the single rule below (both nulls are criteria for every claim); the two differ because the confirmatory rule did not include the permuted-expression null, and it will say so in the table note. Melanoma, Huntington and NSCLC (He 2022, direction A and B) have not been run by the author; for melanoma only labels, metadata and the gene list were opened (no expression value, no fit); Huntington has not been opened at all. The NSCLC (He 2022) myeloid results of the 4480 project were seen; the focal type here is set by a rule (below) and may differ.

## Datasets, units and focal types
| dataset | tissue, platform | units (held out as a whole) | focal type | reference for markers | status of data |
|---|---|---|---|---|---|
| SEA-AD MTG | cortex, MERFISH, 140 genes | 27 donors (all sections of a donor out together) | neurons (Ex + In; Allen classes Glutamatergic + GABAergic) | Allen SEA-AD trimmed_means.csv, sets as committed | local |
| Zenodo 16703438 | cortex, Xenium, 366 genes | 8 donors (BA9 + BA17 of a donor together; BA18 excluded as before) | neurons (`celltypes` Ex*, In*) | same Allen table, sets as committed | local |
| NSCLC, He 2022 | lung cancer, CosMx, 960 genes | 5 patients (all slides of a patient together: Lung5 Rep1-3, Lung9 Rep1-2, Lung6, Lung12, Lung13) | by the rule below, at run time | Bruker LungCancer_6k | on the VM only, not downloaded yet |
| SIMVI melanoma | melanoma TMA (immune-checkpoint cohort), CosMx, 960 genes (Zenodo 14708000, Melanoma_5612.h5ad, md5 679da7c91a3563fc412eef5edbac851c, CC BY 4.0) | 25 patients (one TMA core each, 56,761 cells, 951 to 6,040 cells per core); a unit needs at least 100 focal cells to be scored | macrophage (override of the panel rule, Amendment A3; T CD8 as SECONDARY) | Bruker SkinCancer_6k | inspected (labels only) |
| Huntington frontal cortex | cortex, MERFISH, 188 genes (adata_short_all.h5ad) | 14 donors (6 control + 8 HD per the Dryad README); HD versus control as a stratum | neurons (cluster_general; names to be read from the file) | Allen table restricted to the panel overlap | pending, download via a lab account (second Amendment) |
Not now: Vannan lung, LIBD, fetal cortex. GBM-Space waits for labels.

### Caveats stated up front
- Zenodo labels were partly transferred from a SEA-AD-trained classifier; the markers come from the Allen table, not from this dataset's expression, so the markers do not touch the expression values, but the labels are not independent of SEA-AD.
- Bruker profiles are vendor-assigned labels from an unrelated CosMx 6k experiment; some genes (high CosMx versus scRNA discordance) were removed by the vendor.
- Huntington: the 8 HD donors are not controls; stage is a stratum, not a covariate.

## References per panel (committed before any run)
| panel | file | sha256 | sizes (focal / other / neither) |
|---|---|---|---|
| SEA-AD 140 genes | results/gene_sets_reference.csv (rows tissue = cortex; columns rule_a_threshold_set, rule_b_rank_set) | cf7f7b2487510eb5519061c056b4eb2d4afaf23a78404cb7c943a3430656132f (whole file, GBM rows included) | A 91 / 24 / 25; B 35 / 33 / 72 |
| Zenodo 366 genes | results/gene_sets_confirmatory_zenodo16703438.csv | c64605a23873ff42865554a1ca3c6118ebde66bff47f424a80b2d0e6e7ff8c5e | A 183 / 83 / 100; B 68 / 53 / 245 |
| Allen reference (both cortex) | trimmed_means.csv, 23,996,905 B | e6355e0ed385a5b75a7fae15d80a0d1e6dbec5dec21c881d86f019cbd8d5e6d0 | n/a |
| NSCLC | data/bruker_cosmx/LungCancer_6k.profiles.csv and .cellcounts.csv (scripts/breadth_fetch_reference.py; not committed), LICENSE copy in results/breadth_reference/ | profiles 15f18b491f94af6a11aa49e32af120c99bdf647bf59b0070278760247a9aa602; cellcounts b08aa8e0cb9219d9baeea563c1dd2b6ecacb12f81cb3c5824e523773f0b177e6; license cc9e3de57e63d8966b151d968c38046f948c205422ee73aac37e4ceb9e5a2faf | computed at run time on the real 960 panel |
| Melanoma | data/bruker_cosmx/SkinCancer_6k.profiles.csv and .cellcounts.csv (same script; not committed) | a8329d76baeb7f7fd7e05deae908a54bed73fdc6597390e2dae05098a5a1ab15; b2cc492cb6b90c87916d4852a4435005eb7a06107a04348199aa149c9cb3b0ff | computed from the panel in the h5ad before the melanoma run (single focal type, so rule A decides; fine type expected to fail, then the lineage fallback of Amendment A2) |
| Huntington | Allen table above restricted to the 188-gene panel; script scripts/gene_sets_confirmatory_zenodo16703438.py logic (rules A, B as in scripts/gene_sets_reference.py) | computed after the owner supplies the file; committed before the Huntington run | see stop rule |
Rules (docs/GENE_SETS.md): cortex = log2 trimmed-mean difference, threshold 1.0 (rule A), top 10 per type (rule B). CosMx references = net mean counts, `d = log2((top_F + 1) / (top_other + 1))`, rule A: marker if d >= 1 (mirror <= -1 for other); rule B: top 10 per type by that difference. Code: scripts/breadth_reference_rule.py. NSCLC, melanoma and Huntington gene sets are computed at run time from a committed reference plus the real panel, by the committed code, and the resulting CSV is committed before that dataset's first model fit (its sha256 recorded in the first results file). Panel overlap with the NSCLC 960 genes is not known yet (indicative proxy only, docs/GENE_SETS.md).
Stop rule: fewer than 15 genes on either side under a rule means that rule's gene-set analyses are not run; if neither rule qualifies, direction B is all-genes only and that is said. The primary analysis always uses all panel genes. Rule B on a single focal type has at most 10 focal genes by construction, so for NSCLC and melanoma (single focal type) rule B never qualifies; rule A decides, and on the proxy panel rule A gave 0 or 1 focal markers per NSCLC candidate, so the NSCLC fine type is expected to fail (informative, not decided). For NSCLC and melanoma the lineage fallback of Amendment A2 is tried before direction B is declared all-genes only. The proxy panel is the 960-gene list of the melanoma CosMx file (804 of 960 genes in the NSCLC reference); with it rule A gave 0 or 1 focal markers for each of the 14 candidates.

## The NSCLC focal-type rule (fixed here, applied at run time)
1. Candidates = the 14 reference groups of results/breadth_reference/nsclc_candidate_map.json (B cell, Plasmablast, NK cell, T cell CD4, T cell CD8, T cell regulatory, Endothelial A+B, Epithelial, Fibroblast, Conventional dendritic cell, Plasmacytoid dendritic cell, Macrophage, Monocyte, Neutrophil). Tumour (all He 2022 tumour clusters; reference Malignancy) is excluded as focal and stays on the other side. Plasma, Lung cell, Myeloid have no He 2022 counterpart: not candidates, stay on the other side.
2. He 2022 labels map to candidates: B-cell -> B cell; plasmablast -> Plasmablast; NK -> NK cell; T CD4 naive + memory -> T cell CD4; T CD8 naive + memory -> T cell CD8; Treg -> T cell regulatory; endothelial -> Endothelial; epithelial -> Epithelial; fibroblast -> Fibroblast; mDC -> Conventional dendritic cell; pDC -> Plasmacytoid dendritic cell; macrophage -> Macrophage; monocyte -> Monocyte; neutrophil -> Neutrophil; mast and unlabeled -> no candidate.
3. Eligible: at least 5,000 focal cells in total and at least 5 patients with at least 200 focal cells each.
4. For each eligible candidate count rule A markers on the real panel (focal side: d >= 1 on the top focal type versus the top other type, as above). Choose the eligible candidate with the most rule A focal markers; tie-break: more focal cells; further tie: alphabetical. The marker count and cell count per candidate are written to results/breadth/nsclc_focal_rule.csv before any model fit.
5. If no candidate is eligible, NSCLC is reported as "cannot be decided" (no fallback to myeloid).

## Definitions (exact)
Units: the held-out units in the table above; every per-unit number is computed on that unit alone.
- Ceiling and score, stated once. Direction A (niche from cell; 4480 pipeline, DM head) scores R2 divided by the Spearman-Brown reliability of the composition target (split-half). Direction B (cell from niche; 4762 suite) scores contrast r divided by the square root of the Spearman-Brown reliability (`ceiling_bound` in sherlock_spatial/models.py). Each is the matched bound for its own score type (R2 is a squared correlation, r a correlation); the two fractions are different quantities and are never mixed in one column or averaged.
- Within-sample fraction (A): fraction of ceiling from the 4480 within-sample block holdout, mean over units. Within-sample score (B): per-fold score on the fold's labels (30-cell floor) divided by the unit's pooled out-of-fold ceiling (the adopted score), mean of folds per unit. Adopted only if, for the permuted-expression null: mean null gain after squares is not positive beyond +0.005 and mean null |r| is below 0.02; if the null violates this, the within-sample B score is reported as not adopted and every claim that depends on it is "cannot be decided".
- Leave-one-sample-out (LOSO): all cells of the held-out unit, model trained on the other units; one score per unit.
- Loss = within-sample fraction minus LOSO fraction, in points of fraction of ceiling, per unit (A), then mean over units.
- Oracle district context (A): the true composition of the rings (annulus 50-100 um excluding 1-hop and 2-hop Delaunay neighbours; ring 100-200 um) from all labelled cells is added to the LOSO model ("LOSO DM + oracle context", niche/context.py `rings`, niche/evaluate.py `run_loso(use_ctx=True)`).
- Context recovery = (oracle - LOSO) / (within - LOSO), from the unit means; also reported per unit as a range. If (within - LOSO) is under 0.03 the ratio is not defined (reported as "no loss to recover").
- Sparse survey (A): per section, a random fraction of all cells (10, 3 and 1 percent) is treated as labelled; the rings are built from labelled cells only; training units get independent draws at the same rate; 5 draws; the 100 percent reference uses the same annulus. Reported with the number of labelled cells per 100 um disc (median over focal cells) per rate and dataset, because the same fraction means different counts on different platforms. Descriptive; no decision rule.
- Placebo and p-value (contact-scale signal): placebo = the direction A model refit with the neighbor-composition labels shuffled across the focal cells of the same sample (features unchanged) and scored in exactly the same way (same folds, same ceiling); 100 shuffles (seeds 0 to 99). Placebo fraction = mean over units. p = (1 + number of the 100 placebo fractions that are >= the real fraction) / 101. If a dataset is too large for 100 full refits, each unit uses a fixed random subsample of 50,000 focal cells (seed 0) for the placebo test only, and the real fraction is recomputed on the same subsample for that test; the reported within fraction stays the full one. No fixed bar on the fraction itself; it is reported alongside.
- Gain after squares (B) = score(c) - score(b), designs a additive, b + squares, c + squares + pairs, ridge alpha 1.0, lowfrac controls, 100 um Delaunay cap (all as in scripts/08_seaad.py and docs/PREREGISTRATION_CONFIRMATORY.md). Shuffled-columns null: c_shuf (pair columns row-shuffled among the cells of each unit), gain_shuf = score(c_shuf) - score(b). Permuted-expression null: expression rows permuted among the cells of each unit, everything else unchanged, gain_perm = null score(c) - null score(b).
- A gain passes a null when the mean over units of (gain - null gain) exceeds +0.005. A gain "fails the nulls" when it fails either null. Both nulls are criteria for every claim, in the within-sample and the LOSO scoring.
- Additive to within a few percent: gain after squares below 0.03 of the ceiling, OR any gain that fails either null.
- Interaction genes: genes with held-out per-gene R2 gain of c over b (as scripts/07_interaction_genes.py, made dataset-general), tested for enrichment against rule A and rule B reference marker sets with a hypergeometric test against the base rate (panel genes in the set / panel genes); reported only where the sets pass the stop rule; descriptive.

## The two directions (quantities and where they are computed)
Direction A: niche from cell. Code: 4480 niche-project (main; entry points niche/evaluate.py `build_section`, `run_within`, `run_loso`, `run_loso(use_ctx=True)`; niche/model.py `train_dm`; niche/context.py `rings`). The sparse survey exists only as inline code in notebooks/06_context.ipynb part G0d and is ported to a function without any change of definition before the run; the placebo is new code with the definition above. New loaders needed: Zenodo (h5ad), melanoma, Huntington, NSCLC (He 2022) with the focal type from the rule. Quantities: within fraction; LOSO fraction; loss; oracle context; context recovery; sparse survey at 10, 3, 1 percent; placebo fraction and p.
Direction B: cell from niche. Code: this repo, sherlock_spatial/models.py (`ceiling_bound`, `within_patient`, `fold_score`, `pool_*`), scripts/08_seaad.py (SEA-AD, `SEAAD_H5AD`, `--focal neurons`), scripts/confirmatory_zenodo16703438.py (Zenodo; rerun as needed to score under the new rule), scripts/07_interaction_genes.py (to be made dataset-general), spatialkit/holdout.py (block holdouts). New loaders: NSCLC (960 genes; patient as unit), melanoma, Huntington. Quantities: score of a, b, c and c_shuf per unit, within and LOSO; gains after squares; both nulls beside every gain; interaction genes.

## Claims and decision rules (stated before the run; per dataset)
Notation: unit means over the units of the dataset. "Cannot be decided" also applies whenever fewer than 5 units have a valid score, the within-sample permuted-expression null violates the adoption rule above (claim 3 only), or the focal type is not set (NSCLC rule step 5).
| # | claim | pattern holds | pattern does not hold | cannot be decided |
|---|---|---|---|---|
| 1 | contact-scale signal within a sample (A) | within fraction exceeds the placebo, p < 0.05 on 100 shuffles | p >= 0.05 | placebo not run or fewer than 5 units |
| 2 | district-scale loss across samples (A) | loss >= 0.10 (10 points of fraction of ceiling, mean over units) | loss < 0.10 | claim 1 does not hold (no within signal to lose), or fewer than 5 units |
| 3 | additive to within a few percent (B, within-sample scoring) | gain after squares < 0.03 of ceiling, or the gain fails either null | gain >= 0.03 and passes both nulls | within-sample null not adopted |
| 4 | no transferable interaction (B, LOSO) | LOSO gain after squares < 0.03, or fails either null | LOSO gain >= 0.03 and passes both nulls | fewer than 5 units |
The loss threshold of 10 points (the 4480 "loss" language) was proposed as a default and accepted by the owner (Amendment A1). "Pattern holds for a tissue" = claims 1 to 4 all hold; any "does not hold" is stated per claim; "cannot be decided" claims are listed, and no claim is turned into a pass by the others. The context recovery, sparse survey, interaction genes, squares and pairs separately, and gene-set subsets (A and B focal and other) are reported and never enter a decision.

## Summary table, figure, outcome
Table columns, one row per dataset: within, across (LOSO), loss, context recovery, additive fraction (score(a) / score(c), within and LOSO), interaction gain (after squares, within and LOSO), shuffled-columns null, permuted-expression null. Zenodo's confirmatory PASS is shown in a note under its row (rule differs). One figure: panels per quantity (within and LOSO fractions with the placebo; loss and context recovery; gain after squares with both nulls), tissues as colours. BREADTH.md states per tissue whether each of the four parts holds, with the numbers and no framing, in the style of the Outcome section of docs/PREREGISTRATION_CONFIRMATORY.md. The commit hash of this file and of each gene-set file is recorded in the results.

## Compute plan
1. Laptop (about 4.5 GB free; RAM 16 GB): SEA-AD neurons and Zenodo neurons (direction A estimated laptop 8-16 h and 6-12 h; direction B minutes to 2 h; the Zenodo h5ad is loaded through prepared_neurons.npz).
2. Laptop: melanoma (one 478 MB h5ad) and Huntington (1.43 GB h5ad, once the file is available) after the cortex sets.
3. NSCLC last, on the VM falak-pabari-cll-cpu: download approved by the owner (12.24 GB: 8 per-slide flat-file archives + the Giotto object, from s3://nanostring-public-share/SMI-Compressed/); flat files stay on the VM; only tables and figures come back. The VM is not started or touched by this document; the owner schedules the run.
Sparse survey and LOSO on neurons: the VM if the laptop is too slow (the owner decides).

## What would change nothing
Any post hoc choice (another reference, a lineage grouping other than that of Amendment A2, threshold, graph radius, control, alpha, floor, fraction, focal type, dropping or reweighting units, a different cell-type column, another ceiling or score, a different loss threshold than the default if changed after the run) is exploratory and is labelled exploratory; it does not change a claim's stated verdict. A technical crash before results exist may be fixed and rerun with the design unchanged, and this will be stated. The earlier Zenodo PASS and all earlier SEA-AD and GBM results are not changed by the breadth table.

## Choices fixed here (without a rule in the brief, or defaulted)
- 14 NSCLC candidates and the He label map; tumour excluded; plasma, lung cell, myeloid not candidates; minimum 100 cells for a reference type; focal side = group of reference types, other side = all other reference types (lineage grouping only in the fallback of Amendment A2).
- Claims 3 and 4 use the same quantity (gain after squares, 0.03) in different scorings (within and LOSO); passing a null = mean (gain - null gain) > 0.005; null validity (+0.005, |r| < 0.02) = owner's rule, applied to the within-sample score only; LOSO claims use the pass-a-null test alone.
- Placebo = labels shuffled within sample; 50,000-cell subsample allowance for the placebo test.
- Loss threshold 10 points; context recovery undefined below a 3-point loss; unit minimum 5.
- Melanoma and Huntington focal rules and units: see the sections below.
- Sparse survey: 5 draws, same annulus in microns.
- Datasets keep their own panels; no pooled claim.

## Melanoma (SIMVI, Zenodo 14708000): labels, panel and focal rule
Inspected: obs and var only (scripts/inspect_h5ad_labels.py; no expression value, no fit); results/breadth_scoping/inspection_melanoma.md. Outcome and clinical columns exist in the file (response, progression, survival, treatment); they are NOT used. The author `niche` column is NOT used. Coordinates `obsm['spatial']` are CosMx global pixels (median nearest-neighbour distance about 47 px per core); microns = pixels x 0.18 (vendor value, to be confirmed against typical cell size before the run; the 100 um cap and the annuli are applied in microns). Each patient has one core, so there is no within-patient replicate; the held-out unit is the patient/core.
Neighbor types (coarse, committed): T CD8 (T CD8 memory + naive), T/NK other (Treg, NK), macrophage, tumour (Tumor_a to Tumor_f), B/plasma (B-cell, plasmablast), fibroblast, endothelial, other (pDC, mast). Design columns = the non-focal types. The author labels are not independent of the data (they come from the original CosMx analysis), as for NSCLC.
Focal rule (the NSCLC rule with the sizes scaled to this TMA, fixed here after seeing label counts, which is disclosed): candidates = the 10 groups of results/breadth_reference/melanoma_candidate_map.json (macrophage, T CD8, Treg, B-cell, plasmablast, pDC, NK, mast, fibroblast, endothelial); tumour excluded; reference = Bruker SkinCancer_6k (types under 100 reference cells dropped); eligible = at least 2,000 focal cells in total and at least 5 patients with at least 100 focal cells each; choose the eligible candidate with the most rule A focal markers on the 960-gene panel of the file, tie-break more cells. Eligible: macrophage (3,101 cells, 11 patients) and T CD8 (2,201 cells, 5 patients); fibroblast 1,488, endothelial 1,261, Treg 1,205 and B-cell 1,129 cells are not. Rule A focal markers on the panel (804 of 960 panel genes are in the reference): T CD8 1 (CCL5, d = 1.10), macrophage 0 (best d = 0.48). The panel rule picks T CD8, on a margin of one gene (1 marker against 0). OVERRIDE (Amendment A3): the focal type is macrophage. T CD8 is run as SECONDARY (labelled, not in any claim). The expected verdict for melanoma is "cannot be decided"; that is accepted and reported.
Gene sets: rule A gives 0 to 6 focal markers for every candidate (T CD8 1), rule B at most 10 focal by construction: the fine types fail the stop rule, so the lineage fallback of Amendment A2 (myeloid) is tried; if it also fails, melanoma direction B is all-genes only. Direction A is unaffected.



## Huntington frontal cortex MERFISH (Dryad fj6q57485): what is fixed and what is not yet known
Dataset: adata_short_all.h5ad (1.43 GB, sha256 417fcdaa8299deb74bb29d7bc2769bc55a75840f21d2779aa6c04b5338e6df46 per the Dryad file list), 428,973 cells x 188 genes, 6 controls + 8 HD donors (README), CC0. The download was NOT possible from this environment (Dryad returns 401 for the API without a token and 403 to command-line clients; the Chrome extension was not connected), so the file has not been opened: the label vocabulary, panel and donor table are therefore NOT inspected. From the Dryad README, obs holds: sample, HD (True or False), patient, batch, cluster_general (major type), cluster_names (type or subtype), leiden, BBData ('new' extended or 'old' original dataset), volm, total_counts; obsm X_spatial, X_raw (raw counts), X_pca, X_umap; X is total-count normalised and log1p. There is no Braak stage or cortical region column in this file's README (layer and aggregate fields are in the 1,128-gene file only): HD (True) versus control (False) is the ONLY stratum (Amendment A4). The owner downloads the file.
Fixed here: units = `patient` (14 donors; samples of a donor together); focal = cells whose `cluster_general` (else `cluster_names`) names an excitatory or inhibitory neuron, the class list to be written to results/breadth_scoping/inspection_huntington.md and committed BEFORE any expression value is read; neighbor types from `cluster_general`; reference = Allen trimmed_means.csv restricted to the panel genes present in it, rules A and B as in scripts/gene_sets_reference.py with focal = the 18 Allen neuronal subclasses, other = Astro, Oligo, OPC, Endo, VLMC, Micro.PVM (as for Zenodo); counts from X_raw. Stop rule: fewer than 15 genes on either side under rule A or rule B means direction B is all-genes only, and it is said so. Stage strata: results reported for all 14 donors and for the controls and HD separately (6 and 8 units; 5-unit minimum met).
Not fixed (needs the file): the neuron class list, the number of genes per rule side and stop-rule outcome, cells per donor, coordinate units. They are recorded in inspection_huntington.md by a labels-and-panel-only pass before the Huntington run; any change of the rules above after that is not allowed.



## Outcome (to be written after the runs, in the style of docs/PREREGISTRATION_CONFIRMATORY.md)
Not yet run.

## Amendment (2026-12-20): owner decisions, made before any NSCLC or melanoma model result
State of origin/paper when this was written: results/breadth/ already held cortex results. Direction B for SEA-AD and Zenodo 16703438 (per-unit and summary tables with a verdict column, interaction genes) had been pushed in commit 46bfbe9, re-scored from stored per-fold tables under the rule above. So the cortex direction B verdicts were available when these decisions were taken. results/breadth/ held no NSCLC, melanoma or Huntington result and no direction A result. No rule for the cortex datasets is changed here.

A1. Loss threshold. 10 points is accepted. Known within-to-across losses when it was set (owner's figures): GBM 38 points, lung about 17, cortex microglia 16.5. All are above 10. Check against niche-project files: GBM 38 agrees (results/ring_js_dataset_summary.csv); microglia 16.5 agrees with the layer-stratified run (results/seaad_layers_table.csv; the unstratified results/seaad_verdict.csv gives 19.1); for lung, ring_js_dataset_summary.csv gives 52 points (NSCLC myeloid) and no file giving about 17 was found.

A2. Lineage fallback (NSCLC and melanoma), fixed before results.
Trigger: rule A on the fine focal type gives under 15 focal markers on the real panel. Then reference types and dataset labels are regrouped into five lineages and rule A is applied again with focal = the lineage containing the focal type (only that lineage is tried), other = each of the remaining lineages. If either side is still under 15, direction B runs all genes only. Direction A keeps the fine focal type and its neighbor types in every case. The NSCLC focal-type rule still counts markers on fine types.
Reference types:
| lineage | LungCancer_6k | SkinCancer_6k |
|---|---|---|
| myeloid | Macrophage, Monocyte, Myeloid, Neutrophil, Conventional dendritic cell, Plasmacytoid dendritic cell | Macrophage, Monocyte, Neutrophil, Conventional dendritic cell, Plasmacytoid dendritic cell, Mast cell |
| lymphoid | B cell, Plasma, Plasmablast, NK cell, T cell CD4, T cell CD8, T cell regulatory | same seven names |
| stromal (endothelium included) | Endothelial A, Endothelial B, Fibroblast | Endothelial, Fibroblast |
| epithelial or tumour | Epithelial, Lung cell, Malignancy | Keratinocyte, Malignancy A, Malignancy B |
| neural | none | none |
Dataset labels:
| lineage | NSCLC (He 2022) | melanoma |
|---|---|---|
| myeloid | macrophage, monocyte, mDC, pDC, neutrophil, mast | macrophage, pDC, mast |
| lymphoid | B-cell, plasmablast, NK, T CD4 naive, T CD4 memory, T CD8 naive, T CD8 memory, Treg | B-cell, plasmablast, NK, T CD8 naive, T CD8 memory, Treg |
| stromal | endothelial, fibroblast | endothelial, fibroblast |
| epithelial or tumour | epithelial, tumor 5, 6, 9, 12, 13 | Tumor_a to Tumor_f |
| neural | none | none |
Unlabeled cells belong to no lineage.
Aggregation: reference types under 100 cells are dropped first; then each lineage's value for a gene is the cell-count-weighted mean of the net mean counts of its types, x_L = sum(n_t x_t) / sum(n_t), n_t from the cellcounts file. The contrast is d = log2((x_focal + 1) / (max of x_L over the other non-empty lineages + 1)); thresholds and the 15-gene stop are unchanged. Rule B stays limited to 10 focal genes and so never qualifies.
Direction B cells: if the retry passes, direction B for that dataset (all-genes and gene-set analyses) takes the dataset cells of the focal lineage as its focal cells, so that cells and gene sets match, and is labelled "lineage"; if it fails, direction B keeps the fine focal type, all genes only. The aggregation is added to scripts/breadth_reference_rule.py, exactly as defined here, before the first NSCLC or melanoma fit. For melanoma the focal lineage is myeloid.

A3. Melanoma focal type: macrophage. This OVERRIDES the panel rule, which picks T CD8 on a one-gene margin (1 marker against 0). The panel marks neither type well, so the tie goes to the type that makes the cross-tissue comparison with the GBM and lung myeloid cells. The expected verdict is "cannot be decided" and it is accepted. T CD8 takes the SECONDARY place.

A4. Huntington: the owner downloads the file. HD versus control is the only stratum.

A5. Bruker profile and cell-count files are no longer committed. scripts/breadth_fetch_reference.py downloads them from Bruker's repository at commit cbc4e32dc05511fb45297b7072f1410dab54919f into data/bruker_cosmx/ (git-ignored) and verifies the sha256 values above. Git history before this amendment still contains the copies.

A6. Accepted defaults: the within-sample null-validity rule; the placebo shuffled within sample, with the 50,000-cell subsample for the placebo only; the 100-cell minimum per reference type.

Body text edited for this amendment: the header; the melanoma row of the dataset table; the NSCLC and melanoma rows and the stop-rule paragraph of the reference section; the sentence on the loss threshold under the claims table; "What would change nothing"; the first of the "Choices fixed here"; the melanoma focal rule and gene-set sentences; the Huntington stratum sentence.

## Amendment (2026-12-20, second entry): Huntington download
Huntington frontal cortex MERFISH: the owner's download is blocked by Dryad's new-account rule (downloads disabled for 3 weeks). Status: "pending, download via a lab account". The suite proceeds without the Huntington dataset; its row stays empty in the breadth table until the file arrives; design and rules are unchanged for when it does. Body text edited: the status cell of its row in the dataset table.

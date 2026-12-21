# Results memo for Lingting

Date 2026-12-21. Branch `paper`. All results are exploratory. Every number below is copied from, or computed by plain arithmetic from, a committed file named in the Sources line under each table. Files in the private 4480 repository are cited as "niche-project" (branch main, commit 01d11d8).

Datasets. SEA-AD = Seattle Alzheimer's Disease Brain Cell Atlas, MTG = middle temporal gyrus, MERFISH = multiplexed error-robust fluorescence in situ hybridization. CosMx (Bruker) and Xenium (10x Genomics) are imaging platforms. SIMVI = the melanoma data released with the SIMVI method. NSCLC = non-small cell lung cancer. GBM = glioblastoma.

Terms. Direction A predicts a cell's niche (neighbour-type composition) from its expression, scored as R2 (coefficient of determination) over the Spearman-Brown split-half reliability. Direction B predicts expression from the niche, scored as Pearson r over the square root of its own reliability. Both are "fractions of ceiling". LOSO = leave-one-sample-out (train on the other donors or patients, score the held-out one). Within = trained and scored inside one sample on held-out block tiles. Loss = within minus LOSO, in points. Context recovery = (oracle - LOSO) / (within - LOSO), where the oracle adds the true composition of the 50-100 um and 100-200 um rings to LOSO. Additive fraction = additive model / model with squares and pairs. Gain after squares = (+squares+pairs) minus (+squares).

## 1. Breadth table

One row per dataset. Focal type in the first column. H = holds, D = does not hold, C = cannot be decided (fewer than 5 units). w / L = within / LOSO.

| Dataset (focal type) | Units | Within (A) | Placebo mean, p | LOSO (A) | Loss (points) | Context recovery | Additive fraction (B) w / L | Gain after squares w / L | Shuffled-columns null w / L | Permuted-expression null w / L | Registered claims 1 / 2 / 3 / 4 | Second readings: claim 1 / samples with ceiling > 0 and >= 500 focal cells |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| SEA-AD MTG, MERFISH (neurons) | 27 donors | 0.301 | -0.040, p 0.010 | 0.197 (tiles) | 10.4 [^1] | 4.91 [^3] | 0.987 / 0.963 | -0.0025 / +0.0141 | -0.0002 / +0.0041 | -0.0032 / -0.0002 | H / H / H / H | H / 27 of 27, sufficient [^8] |
| Zenodo 16703438, Xenium cortex (neurons) | 8 donors | 0.447 | -0.039, p 0.010 | 0.318 (tiles) | 12.9 | 2.97 [^3] | 0.977 / 0.966 | -0.0045 / +0.0036 | -0.0001 / +0.0001 | -0.0031 / +0.0038 | H / H / H [^2] / H | H / 8 of 8, sufficient |
| CosMx NSCLC (myeloid), POST HOC [^5] [^6] | 5 patients | 0.374 | -0.026, p 0.010 | 0.017 (tiles -0.067) [^4] | 35.7 (tiles 44.1) | 1.38 (tiles 1.21) | 0.989 / 0.981 | +0.0029 / -0.0086 | -0.0000 / +0.0077 | +0.0049 / -0.0046 | H / H / H / H | H / 5 of 5, sufficient |
| SIMVI melanoma, CosMx (macrophage) [^7] | 25 patients (11 scored, 8 with a within score) | -0.336 | -0.614, p 0.010 | -0.692 (tiles -0.913) [^4] | -20.7 (tiles 4.1) | n/a (tiles 7.94) | n/a | n/a | n/a | n/a | H / D / C / C | D / 1 of 25, insufficient |
| GBM Xenium (myeloid), NOT RECOMPUTED [^9] | 4 patients | 0.794 | not computed | 0.410 (tiles) | 38.4 | 0.78 (computed) | 0.968 / 0.965 (computed) | +0.0091 / -0.0059 | -0.0000 / +0.0051 | -0.0080 / -0.0020 | not scored [^9] | not scored / insufficient by construction (4 patients < 5) |
| Huntington [^10] | pending | | | | | | | | | | | |

Sources: results/breadth/summary_table.csv, results/breadth/second_readings.csv, results/breadth/BREADTH.md, results/breadth/DEVIATIONS.md. GBM row: niche-project results/ring_js_dataset_summary.csv (row GBM), niche-project results/gbm_per_patient.csv, results/permuted_control.csv and results/gain_with_shuffled_control.csv (GBM, lowfrac, alpha 1.0, all348, fold_pooled mean of 4 patients and lopo).

[^1]: SEA-AD loss is fragile. The mean of 10.4 points passes the 10-point rule, but the median per-donor loss is 0.1 points. Without donor H21.33.028 the mean is 3.6 points (post hoc).
[^2]: Zenodo claim 3 depends on the null r reading. |mean r| over donors is 0.014 and passes the 0.02 limit (adopted). Mean |r| is 0.0205 and fails, which would make claim 3 "cannot be decided". The earlier Zenodo confirmatory PASS used its own rule, without the permuted-expression null.
[^3]: Context recovery above 1 means LOSO with oracle context scores above the within-sample model without context.
[^4]: SEA-AD, Zenodo and GBM LOSO are scored on the 5 held block tiles. Melanoma and NSCLC are scored on all focal cells of the held-out unit (primary), tiles in parentheses (DEVIATIONS.md items 1, M1, N6).
[^5]: POST HOC second reading, declared after the registered plasmablast results were seen (amendment 4, commit 7609d22). Prior reason: the 4480 myeloid result, within 0.333, LOSO -0.188, loss 52.1 points (niche-project results/ring_js_dataset_summary.csv, row nsclc). Focal = macrophage, monocyte, mDC, pDC, neutrophil, mast.
[^6]: Registered NSCLC row, focal = plasmablast (picked by the marker rule on a one-gene margin): within -0.061, placebo -0.141 (p 0.010), LOSO -0.453, loss 39.2 points, context recovery 1.31, direction B on 2 units. Claims H / H / C / C. Second readings: claim 1 D, 4 of 5 samples, insufficient. The within fraction is negative, so claim 1 holds only because the placebo is worse.
[^7]: Melanoma: the registered within fraction is negative, so claim 1 holds only because the placebo is more negative. The negative loss means LOSO (about 2,900 training cells) beats within fits on a few hundred cells. 11 of 25 patients have at least 100 macrophages. No neighbour pair label reaches the direction B floor.
[^8]: Both second readings were written after the cortex and melanoma results were seen (amendment 3). Registered verdicts are unchanged.
[^9]: GBM: not recomputed under the unified code. Rebuild pending. Existing 4480 (A) and 4762 (B) outputs for SNU18, SNU21, SNU25, SNU33, one slide each. The 100-shuffle placebo p does not exist in the old outputs (niche-project results/placebo_snu21.csv is a different 5-permutation test on SNU21 only). Computed here by arithmetic: context recovery from the gbm_per_patient.csv means, (0.709 - 0.410) / (0.794 - 0.410) = 0.78 (0.82 with the G0b oracle, mean 0.724, niche-project results/context_summary.csv), and additive fraction = real_frac_a / real_frac_c of permuted_control.csv. Direction B: all 348 genes, same scoring as the breadth rows. GBM is not in the breadth preregistration, so claims are not scored. With 4 units every claim would read C, and under the second reading GBM is insufficient by construction (4 patients < 5).
[^10]: Huntington: pending, download blocked.

## 2. Direction A and direction B in numbers

Direction A (niche from cell, R2 over the Spearman-Brown reliability).

| Dataset | Within | LOSO, all cells | LOSO, tiles | Loss, all cells / tiles (points) | Oracle (LOSO + true rings) | Context recovery, all cells / tiles | Sparse survey LOSO, 10% / 3% / 1% labelled | Labelled cells per 100 um disc, 10% / 3% / 1% |
|---|---|---|---|---|---|---|---|---|
| SEA-AD neurons | 0.301 | not run | 0.197 | - / 10.4 | 0.709 | - / 4.91 | 0.409 / 0.289 / 0.238 | 3 / 1 / 0 |
| Zenodo neurons | 0.447 | not run | 0.318 | - / 12.9 | 0.700 | - / 2.97 | 0.494 / 0.392 / 0.351 | 4 / 1 / 0 |
| NSCLC myeloid (post hoc) | 0.374 | 0.017 | -0.067 | 35.7 / 44.1 | 0.509 | 1.38 / 1.21 | 0.419 / 0.315 / 0.191 | 15.5 / 5 / 1 |
| NSCLC plasmablast (registered) | -0.061 | -0.453 | -0.566 | 39.2 / 50.4 | 0.061 | 1.31 / 1.14 | -0.062 / -0.206 / -0.339 | 18 / 5.5 / 2 |
| Melanoma macrophage | -0.336 | -0.692 (8 paired units -0.129) | -0.913 | -20.7 / 4.1 | 0.113 (paired units) | n/a / 7.94 | -0.172 / -0.289 / -0.507 | 23.5 / 6 / 2 |
| GBM myeloid (not recomputed) | 0.794 | not computed | 0.410 | - / 38.4 | 0.709 | - / 0.78 (computed) | 0.601 / 0.516 / 0.456 (computed means) | not computed |

Sources: results/breadth/{seaad,zenodo,simvi_melanoma,cosmx_nsclc,cosmx_nsclc/myeloid}/A_summary.csv and A_survey_disc_counts.csv (median of section medians). GBM: niche-project results/ring_js_dataset_summary.csv, results/gbm_per_patient.csv, results/context_sparse_labels_table.csv (G0d columns, mean of 4 patients).

Direction B (cell from niche, r over its square root). Lowfrac controls, ridge alpha 1.0, all genes.

| Dataset, scope | Additive | +squares | +squares+pairs | Additive fraction | Gain after squares | Shuffled-columns null | Permuted-expression null | Net | Units with gain > 0 | Top-15 interaction-gene enrichment p, other-type (focal) |
|---|---|---|---|---|---|---|---|---|---|---|
| SEA-AD, within | 0.657 | 0.668 | 0.666 | 0.987 | -0.0025 | -0.0002 | -0.0032 | -0.0022 | 9 of 27 | 0.772 (0.341), rule A |
| SEA-AD, LOSO | 0.772 | 0.787 | 0.801 | 0.963 | +0.0141 | +0.0041 | -0.0002 | +0.0100 | 23 of 27 | 0.950 (0.341), rule A |
| Zenodo, within | 0.731 | 0.752 | 0.748 | 0.977 | -0.0045 | -0.0001 | -0.0031 | -0.0043 | 0 of 8 | 1.000 (0.003), rule A |
| Zenodo, LOSO | 0.838 | 0.864 | 0.867 | 0.966 | +0.0036 | +0.0001 | +0.0038 | +0.0034 | 7 of 8 | 1.000 (0.016), rule A |
| NSCLC myeloid, within | 0.735 | 0.740 | 0.743 | 0.989 | +0.0029 | -0.0000 | +0.0049 | +0.0029 | 4 of 5 | not applicable (no gene sets) |
| NSCLC myeloid, LOSO | 0.394 | 0.410 | 0.401 | 0.981 | -0.0086 | +0.0077 | -0.0046 | -0.0163 | 1 of 5 | not applicable |
| NSCLC plasmablast, within (2 units, record only) | 0.548 | 0.551 | 0.544 | 1.008 | -0.0067 | +0.0010 | +0.0017 | -0.0078 | 0 of 2 | not applicable |
| NSCLC plasmablast, LOSO (2 units, record only) | 0.538 | 0.566 | 0.571 | 0.943 | +0.0045 | +0.0142 | +0.0075 | -0.0097 | 2 of 2 | not applicable |
| Melanoma | no scored unit | | | | | | | | 0 | not applicable |
| GBM, within (not recomputed) | 0.864 | 0.883 | 0.892 | 0.968 | +0.0091 | -0.0000 | -0.0080 | +0.0091 | 4 of 4 | 0.21 (authors' 285), 0.80 (rule A), SNU21 only |
| GBM, leave-one-patient-out (not recomputed) | 0.694 | 0.725 | 0.719 | 0.965 | -0.0059 | +0.0051 | -0.0020 | -0.0110 | 0 of 4 | not computed |

Sources: results/breadth/{seaad,zenodo,cosmx_nsclc,cosmx_nsclc/myeloid,simvi_melanoma}/B_summary.csv, BREADTH.md (enrichment p). GBM: results/permuted_control.csv (fractions, permuted null), results/gain_with_shuffled_control.csv (gain, shuffled null, net, units), results/spillover/followup/interaction_top15_tests.csv (row native_whole). With the paper's own-ceiling scoring the GBM within row reads 0.887 / 0.908 / 0.918, gain +0.0102, permuted null -0.0143 (results/permuted_control.csv, fold_own).

## 3. Spillover status

Spillover means transcripts from a neighbouring cell counted in the focal cell, which could create a pair-term gain. Three tests ran on one GBM section (SNU21, one patient, 5 block folds). (1) Nucleus-only counts. Gain after squares +0.0057 for the 63 myeloid-state genes (5 of 5 folds) and -0.0003 for the 285 other genes (3 of 5), against +0.0047 and +0.0054 for whole-cell counts. The permuted-expression null for nucleus-only counts (+0.034 for 63 genes, +0.012 for 348) is larger than the real nucleus-only gains. (2) Baysor re-segmentation (a transcript-based segmentation tool) of the whole section. Gains are +0.0084 to +0.0086 with prior confidence 0.2 and +0.0084 to +0.0114 with prior confidence 0, against +0.0052 to +0.0056 for whole-cell counts. Shuffled-columns gains stay near 0. Corrected cells are 26,370 of 34,321 focal cells, with their own ceiling. (3) Equal-depth thinning to the nuclear total (median 65 transcripts). Gains are +0.0052 to +0.0090 (whole-cell) and +0.0050 to +0.0108 (corrected). Interaction genes: the top 15 hold 11 to 14 other-type genes against 12.3 expected, with no enrichment (p 0.21 to 0.97 under the authors' split and rules A and B). What this shows: the gain survives moving transcripts between cells and matching depth. What it does not show: whether spillover causes the gain. Nucleus-only gains cannot be told from their null, row differences are within one fold standard deviation (0.002 to 0.004) on different cell sets, and this is one method, one section and one patient. Status: unresolved.

Sources: results/spillover/baysor_snu21.md, results/f_nuclear.csv (nucleus-only and depth-matched rows, paper scoring. There is no results/final/ folder on this branch), results/spillover/followup/interaction_top15_tests.csv and interaction_top15_tests_thin.csv.

## 4. Open decisions for Lingting

1. The paper's first sentence. Options: the general claim across tissues, or GBM first with the other tissues as tests of breadth. Current default: the general claim (the order of the outline in report/paper_draft.tex).
2. Re-annotating GBM-Space to grow the GBM row. The pilot has 3 tumours, 5 supported pair labels (about 17 in SNU21) and no granulocyte class, with labels transferred by Tangram from a reference (results/spillover/step7_datasets.md). Options: ask the lab to re-annotate, or keep the GBM row. Current default: keep the 4-patient row.
3. The marker rule. Options: rule A (log2 threshold) or rule B (top-10 rank). They differ a lot (cortex focal genes 91 vs 35). For GBM the authors' 63 / 285 split is primary. Granulocytes are unresolved: focal or other (docs/GENE_SETS.md). Current default: authors' split for GBM, rules A and B both reported, granulocytes not assigned.
4. The Xenium spillover question. What could settle it: whole-section ProSeg (a second segmentation tool) on SNU21, or more sections and patients. Whole-section ProSeg was estimated at over 6 hours or out of memory and needs owner approval (results/paper_scoping/spillover_run_plan.md). Current default: report as unresolved.

Status of pending items: Huntington download blocked. GBM rebuild blocked (Zenodo returns 403 to the VM, the virtual machine, and the laptop download is slow). G0d part C unrun.

# Results memo for Lingting

Date 2026-12-21. Branch `paper`. All results are exploratory. Every number comes from the committed file named in the Sources line under its table.

Datasets: SEA-AD = Seattle Alzheimer's Disease Brain Cell Atlas, MTG = middle temporal gyrus, MERFISH = multiplexed error-robust fluorescence in situ hybridization. CosMx (Bruker) and Xenium (10x Genomics) are imaging platforms. SIMVI = the melanoma data released with the SIMVI method. NSCLC = non-small cell lung cancer. GBM = glioblastoma.

Terms: Direction A predicts a cell's niche (neighbour-type composition) from its expression, scored as R2 (coefficient of determination) over the Spearman-Brown split-half reliability. Direction B predicts expression from the niche, scored as Pearson r over the square root of its own reliability. LOSO = leave-one-sample-out. Within = trained and scored inside one sample on held-out tiles. Loss = within minus LOSO, in points. Context recovery = (oracle - LOSO) / (within - LOSO), where the oracle adds the true ring composition (50-200 um) to LOSO. Additive fraction = additive model / model with squares and pairs. Gain after squares = (+squares+pairs) minus (+squares).

## 1. Breadth table

H = holds, D = does not hold, C = cannot be decided (fewer than 5 units). w / L = within / LOSO.

| Dataset (focal type) | Units | Within (A) | Placebo mean, p | LOSO (A) | Loss (points) | Context recovery | Additive fraction w / L | Gain after squares w / L | Shuffled-columns null w / L | Permuted-expression null w / L | Registered claims 1 / 2 / 3 / 4 | Second readings [^8]: claim 1 / samples with ceiling > 0 and >= 500 focal cells |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| SEA-AD MTG, MERFISH (neurons) | 27 donors | 0.301 | -0.040, p 0.010 | 0.197 (tiles) | 10.4 [^1] | 4.91 [^3] | 0.987 / 0.963 | -0.0025 / +0.0141 | -0.0002 / +0.0041 | -0.0032 / -0.0002 | H / H / H / H | H / 27 of 27, sufficient |
| Zenodo 16703438, Xenium cortex (neurons) | 8 donors | 0.447 | -0.039, p 0.010 | 0.318 (tiles) | 12.9 | 2.97 [^3] | 0.977 / 0.966 | -0.0045 / +0.0036 | -0.0001 / +0.0001 | -0.0031 / +0.0038 | H / H / H [^2] / H | H / 8 of 8, sufficient |
| CosMx NSCLC (myeloid), POST HOC [^5] [^6] | 5 patients | 0.374 | -0.026, p 0.010 | 0.017 (tiles -0.067) [^4] | 35.7 (tiles 44.1) | 1.38 (tiles 1.21) | 0.989 / 0.981 | +0.0029 / -0.0086 | -0.0000 / +0.0077 | +0.0049 / -0.0046 | H / H / H / H | H / 5 of 5, sufficient |
| SIMVI melanoma, CosMx (macrophage) [^7] | 25 patients (11 scored) | -0.336 | -0.614, p 0.010 | -0.692 (tiles -0.913) [^4] | -20.7 (tiles 4.1) | n/a (tiles 7.94) | n/a | n/a | n/a | n/a | H / D / C / C | D / 1 of 25, insufficient |
| GBM Xenium (myeloid + microglia), NOT INDEPENDENT [^9] | 4 patients | 0.789 | -0.018, p 0.010 | 0.431 (tiles 0.401) [^4] | 35.8 (tiles 38.8) | 0.77 (tiles 0.73) | 0.974 / 0.982 | +0.0067 / -0.0027 | +0.0000 / +0.0052 | +0.0045 / -0.0030 | C / C / C / C | C / 4 of 4, insufficient |
| Huntington | pending [^10] | | | | | | | | | | | |

GBM is "insufficient" under the same rule that excluded melanoma, by construction because it has only 4 patients, and that is the argument for a larger GBM cohort.

Sources: results/breadth/summary_table.csv, second_readings.csv, BREADTH.md, DEVIATIONS.md, gbm/A_summary.csv, gbm/B_summary.csv.

[^1]: The mean SEA-AD loss of 10.4 points passes the 10-point rule. The median per-donor loss is 0.1 points, and without donor H21.33.028 the mean is 3.6 (post hoc).
[^2]: |mean null r| over donors is 0.014 and passes the 0.02 limit (adopted reading). Mean |r| is 0.0205 and fails, which would make Zenodo claim 3 C.
[^3]: Above 1 means LOSO with oracle context scores above the within-sample model without context.
[^4]: SEA-AD and Zenodo LOSO are scored on the 5 held tiles only. The other rows are scored on all focal cells of the held-out unit (primary), tiles in parentheses.
[^5]: Declared after the registered plasmablast results were seen (amendment 4, commit 7609d22). Prior reason: the 4480 myeloid result, loss 52.1 points (niche-project results/ring_js_dataset_summary.csv).
[^6]: Registered row, focal = plasmablast: within -0.061, placebo -0.141 (p 0.010), LOSO -0.453, loss 39.2, claims H / H / C / C, second readings D and 4 of 5 (insufficient). Claim 1 holds only because the placebo is worse than a negative within fraction.
[^7]: The registered within fraction is negative, so claim 1 holds only because the placebo is more negative. LOSO (about 2,900 training cells) beats within fits on a few hundred cells, hence the negative loss. No pair label reaches the direction B floor.
[^8]: Both second readings were written after the cortex and melanoma results were seen (amendment 3).
[^9]: GBM was analysed before the preregistration, so it is not an independent test. The graph uses a 100 um cap, while the 4480 analyses used 50 um (loss 35.8 here, 38.4 in niche-project results/ring_js_dataset_summary.csv). 347 genes (CEACAM8 left out, docs/GENE_SETS.md). G0d part C (sparse-survey reproduction): 71 of 80 rows within 0.02. The 9 failures reproduce identically on the original inputs, so they come from model training differences against the stored run, not from the rebuild (results/breadth/gbm/g0d_partC.md).
[^10]: Download blocked.

## 2. Direction A and direction B

Direction A, columns not in the breadth table.

| Dataset | LOSO all cells / tiles | Oracle | Sparse survey LOSO, 10% / 3% / 1% labelled | Labelled cells per 100 um disc, 10% / 3% / 1% |
|---|---|---|---|---|
| SEA-AD | not run / 0.197 | 0.709 | 0.409 / 0.289 / 0.238 | 3 / 1 / 0 |
| Zenodo | not run / 0.318 | 0.700 | 0.494 / 0.392 / 0.351 | 4 / 1 / 0 |
| NSCLC myeloid (post hoc) | 0.017 / -0.067 | 0.509 | 0.419 / 0.315 / 0.191 | 15.5 / 5 / 1 |
| NSCLC plasmablast (registered) | -0.453 / -0.566 | 0.061 | -0.062 / -0.206 / -0.339 | 18 / 5.5 / 2 |
| Melanoma | -0.692 / -0.913 | 0.113 (8 paired units) | -0.172 / -0.289 / -0.507 | 23.5 / 6 / 2 |
| GBM | 0.431 / 0.401 | 0.708 | 0.606 / 0.520 / 0.463 | 11.5 / 3.5 / 1 |

Sources: results/breadth/{seaad,zenodo,cosmx_nsclc,cosmx_nsclc/myeloid,simvi_melanoma,gbm}/A_summary.csv and A_survey_disc_counts.csv.

Direction B (lowfrac controls, ridge alpha 1.0, all genes), columns not in the breadth table. a / b / c = additive / +squares / +squares+pairs.

| Dataset | a / b / c within | a / b / c LOSO | Net w / L | Units with gain > 0, w / L | Top-15 interaction-gene p, other-type (focal), w / L |
|---|---|---|---|---|---|
| SEA-AD | 0.657 / 0.668 / 0.666 | 0.772 / 0.787 / 0.801 | -0.0022 / +0.0100 | 9 / 23 of 27 | rule A: 0.772 (0.341) / 0.950 (0.341) |
| Zenodo | 0.731 / 0.752 / 0.748 | 0.838 / 0.864 / 0.867 | -0.0043 / +0.0034 | 0 / 7 of 8 | rule A: 1.000 (0.003) / 1.000 (0.016) |
| NSCLC myeloid (post hoc) | 0.735 / 0.740 / 0.743 | 0.394 / 0.410 / 0.401 | +0.0029 / -0.0163 | 4 / 1 of 5 | no gene sets |
| NSCLC plasmablast (2 units) | 0.548 / 0.551 / 0.544 | 0.538 / 0.566 / 0.571 | -0.0078 / -0.0097 | 0 / 2 of 2 | no gene sets |
| Melanoma | no scored unit | | | | |
| GBM | 0.866 / 0.882 / 0.889 | 0.708 / 0.724 / 0.721 | +0.0067 / -0.0079 | 4 / 0 of 4 | authors' split: 0.963 (0.115) / 0.046 (1.000) |

Sources: results/breadth/{seaad,zenodo,cosmx_nsclc,cosmx_nsclc/myeloid,simvi_melanoma,gbm}/B_summary.csv, {seaad,zenodo,gbm}/interaction_enrichment.csv.

## 3. Spillover status

Spillover means transcripts from a neighbouring cell counted in the focal cell, which could create a pair-term gain. Three tests ran on one GBM section (SNU21, one patient, 5 block folds). (1) Nucleus-only counts. Gain after squares +0.0057 for the 63 myeloid-state genes (5 of 5 folds) and -0.0003 for the 285 other genes (3 of 5), against +0.0047 and +0.0054 for whole-cell counts. The permuted-expression null for nucleus-only counts (+0.034 for 63 genes, +0.012 for 348) is larger than the real nucleus-only gains. (2) Baysor re-segmentation (a transcript-based segmentation tool) of the whole section. Gains are +0.0084 to +0.0086 with prior confidence 0.2 and +0.0084 to +0.0114 with prior confidence 0, against +0.0052 to +0.0056 for whole-cell counts. Shuffled-columns gains stay near 0. Corrected cells are 26,370 of 34,321 focal cells. (3) Equal-depth thinning to the nuclear total (median 65 transcripts). Gains are +0.0052 to +0.0090 (whole-cell) and +0.0050 to +0.0108 (corrected). The top 15 interaction genes hold 11 to 14 other-type genes against 12.3 expected, with no enrichment (p 0.21 to 0.97). What this shows: the gain survives moving transcripts between cells and matching depth. What it does not show: whether spillover causes the gain. Nucleus-only gains cannot be told from their null, row differences are within one fold standard deviation on different cell sets, and this is one method, one section and one patient. Status: unresolved.

Sources: results/spillover/baysor_snu21.md, results/f_nuclear.csv, results/spillover/followup/interaction_top15_tests.csv and interaction_top15_tests_thin.csv.

## 4. Open decisions for Lingting

1. The paper's first sentence: the general claim across tissues, or GBM first.
2. Whether the lab re-annotates GBM-Space to grow the GBM row. The pilot has 3 tumours, 5 supported pair labels and no granulocyte class (results/spillover/step7_datasets.md).
3. The marker rule: rule A (log2 threshold) or rule B (top-10 rank). They differ a lot (cortex focal genes 91 vs 35). For GBM the authors' 63 / 285 split is primary. Granulocytes are unresolved: focal or other (docs/GENE_SETS.md).
4. The Xenium spillover question. What could settle it: whole-section ProSeg (a second segmentation tool) on SNU21, or more sections and patients. Whole-section ProSeg was estimated at over 6 hours or out of memory (results/paper_scoping/spillover_run_plan.md).

Status of pending items: GBM rebuild done (results/breadth/gbm/). Huntington pending (download blocked).

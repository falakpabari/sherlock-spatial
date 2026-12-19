# Ceiling change, two independent switches

## What changed (two separate things)

1. Matched bound (always on): the score is r / sqrt(2 rho / (1 + rho)) instead of r / (2 rho / (1 + rho)), because r is a correlation with the full-sample truth and the Spearman-Brown value is the reliability. One function: `ceiling_bound` in sherlock_spatial/models.py (`reliability` is the old value). The bound is a positive rescale of each ceiling.
2. Pooled out-of-fold scoring (off by default, flag `--pooled` in scripts 04, 05, 06, 08; sherlock_spatial/models.py `within_patient`, `pool_*`): the five held-out blocks are stitched into one prediction per cell and r and the ceiling are computed on the pooled cells (200-cell floor, 50 halves). It is ON PROBATION and DROPPED from the paper (section below). All pooled tables are in results/pooled_probation/.
The paper baseline is `sqrt_only`: exactly the per-fold design as submitted (same folds, each fold scored on its own held-out cells with its own ceiling, 30-cell floor, 20 half-splits, same seeds) with only the ceiling replaced by its square root. Main tables in results/ and figures/ are regenerated this way. results/ceiling_change.csv has three value columns: old_fraction (committed on origin/cortex-followup), sqrt_only_fraction, sqrt_pooled_fraction. Rows are built by scripts/10_ceiling_change.py. SHERLOCK rows (script 03 not runnable here) are re-scored from the stored per-fold ceiling and are sqrt_only by construction.

## Headline fractions (lowfrac, ridge alpha 1.0, contrast score)

| quantity | old | sqrt only (paper) | sqrt + pooled (dropped) |
|---|---|---|---|
| GBM additive, all348, within SNU21 | 0.906 | 0.862 | 0.955 |
| GBM additive, all348, LOPO mean of 4 | 0.703 | 0.694 | 0.694 |
| GBM additive, my63, within SNU21 | 0.839 | 0.767 | 0.931 |
| GBM additive, my63, LOPO mean of 4 | 0.534 | 0.523 | 0.523 |
| GBM additive, non285, within SNU21 | 0.917 | 0.878 | 0.958 |
| GBM additive, non285, LOPO mean of 4 | 0.737 | 0.728 | 0.728 |
| SEA-AD neurons all 140, additive, within donor | 1.185 | 0.807 | 0.968 |
| SEA-AD neurons all 140, additive, LODO | 0.873 | 0.756 | 0.772 |
| SEA-AD neurons all 140, +squares, within donor | 1.205 | 0.822 | 0.986 |
| SEA-AD neurons all 140, +squares, LODO | 0.892 | 0.773 | 0.787 |
| SEA-AD neurons all 140, +squares+pairs, within donor | 1.195 | 0.816 | 1.029 |
| SEA-AD neurons all 140, +squares+pairs, LODO | 0.906 | 0.785 | 0.801 |

## Sqrt-only: sign flips, decisions, fractions above 1

- Gain rows compared old vs sqrt-only: 708. Sign flips: 1. It is results/f_items_seaad.csv, microglia, lowfrac, 2-gene focal-marker set, +squares minus additive within donor (old -0.034, now +0.014). Cause: that set has a split-half rho near or below 0 in some folds; the old Spearman-Brown value was then tiny or negative and the per-fold ratios r / ceiling blew up (old additive fraction 0.11, ceiling 0.27; now 0.73 with ceiling 0.66). The matched bound cannot flip a sign when r is unchanged and the ceiling is positive; the flip is a mean of fold ratios on a degenerate ceiling in a low-signal 2-gene set. No other flip, in any table, including all GBM, nuclear and neuron rows.
- Decisions, all unchanged under sqrt-only: F6 (GBM, lowfrac, alpha 1.0, 63 genes): within SNU21 gain after squares +0.0047 (old +0.0049), positive in 5 of 5 folds; LOPO -0.0311, -0.0085, -0.0224, -0.0005, positive in 0 of 4 (identical to old); the interaction term does not survive. Nuclear refit: folds positive for every model and gene set identical to the old table (non285 nuclear +pairs 3 of 5). SHERLOCK versus linear comparisons use raw r (unchanged). Cortex (old exploratory 08, neurons): no gain changes sign at the summary level.
- Fractions above 1 under sqrt-only: none. 0 of 5,473 compared fractions exceed 1 (old: 1,598 of 7,489, max 2.93; including cortex within donor 1.19). Largest sqrt-only values are GBM within-patient additive fractions near 0.95. This also removes the cortex within-donor fractions above 1 without pooling.

## Pooled scoring: on probation, dropped

Owner rule: pooled scoring is dropped unless the controls come back near zero. Reasons, from the controls in this repo:
- Shuffled-neighborhood placebo under pooled scoring is about -0.58 of ceiling (lowfrac -0.584, avgcomp -0.581), not near zero. Per-fold placebo (sqrt-only) is -0.071 (lowfrac) and -0.007 (avgcomp).
- Permuted-expression control (expression rows permuted among each donor's cells, so no signal): pooled scoring gives r = 0.37 / 0.40 / 0.60 for additive / +squares / +squares+pairs and a spurious gain after squares of +0.20 in 27 of 27 donors (results/cortex_exploratory.md); per-fold and LODO scoring give about 0.
- Shuffled product columns: pooled gain -0.0000 (14 of 27 donors), LODO +0.0041 (25 of 27). The shuffled-columns control alone would not have caught the leak; the permuted-expression control does.
Conclusion: pooled scoring is dropped from the paper; sqrt-only per-fold scoring is the baseline. Pooled numbers stay in results/pooled_probation/ and the sqrt_pooled column only. The stage D cortex verdict is withdrawn (docs/PREREGISTRATION_CORTEX.md, section Outcome).

## Permuted-expression control, both tissues, both per-fold scorings (lowfrac, alpha 1.0)

Expression rows permuted among the cells of each patient/donor; labels and neighbor features kept. Fractions use the real-data ceiling. 'own' = per-fold own ceiling (paper baseline); 'pooled ceil' = per-fold predictions scored against the pooled ceiling (option 0). results/permuted_control.csv.

| tissue | genes | scoring | additive | +squares | +squares+pairs | gain after squares | donors/patients gain > 0 |
|---|---|---|---|---|---|---|---|
| GBM | all348 | per fold, own | +0.0065 | +0.0050 | -0.0093 | -0.0143 | 0 / 4 |
| GBM | my63 | per fold, own | -0.0103 | -0.0080 | -0.0143 | -0.0063 | 1 / 4 |
| GBM | non285 | per fold, own | +0.0126 | +0.0095 | -0.0078 | -0.0173 | 0 / 4 |
| GBM | all348 | per fold, pooled ceil | +0.0026 | +0.0036 | -0.0044 | -0.0080 | 1 / 4 |
| GBM | my63 | per fold, pooled ceil | -0.0184 | -0.0107 | -0.0170 | -0.0063 | 1 / 4 |
| GBM | non285 | per fold, pooled ceil | +0.0098 | +0.0082 | -0.0005 | -0.0087 | 1 / 4 |
| GBM | all348 | lopo | +0.0059 | +0.0091 | +0.0071 | -0.0020 | 2 / 4 |
| GBM | my63 | lopo | +0.0232 | +0.0116 | +0.0146 | +0.0030 | 3 / 4 |
| GBM | non285 | lopo | -0.0005 | +0.0078 | +0.0043 | -0.0035 | 2 / 4 |
| cortex neurons | all140 | per fold, own | +0.0100 | +0.0124 | +0.0089 | -0.0035 | 14 / 27 |
| cortex neurons | all140 | per fold, pooled ceil | +0.0067 | +0.0084 | +0.0052 | -0.0032 | 11 / 27 |
| cortex neurons | all140 | lodo | -0.0197 | -0.0165 | -0.0166 | -0.0002 | 12 / 27 |

GBM rows are the mean of the 4 patients (seeds 0-2, 5 folds); per-patient and SNU21 rows are in the csv. LOPO/LODO rows are the held-out patient/donor. Every model fraction is within about 0.03 of zero; no scoring leaks. The null gain is slightly NEGATIVE (richer models overfit noise), the opposite sign of a leak.

## Within-donor design options (results/cortex_within_design.csv)

Thresholds fixed before computing: (i) |mean placebo fraction| < 0.05; (ii) mean additive fraction over donors < 1; (iii) permuted control |gain after squares| < 0.005 and |r| < 0.02 per model. Option 0 (per-fold predictions against the pooled ceiling) is adopted only if the control is about 0 in BOTH tissues (the same |gain| < 0.005 test on GBM). The real +pairs gain is tabulated but was not used to choose.

| option | usable folds / donors | placebo | additive | additive max donor | null gain | passes (i)-(iii) | real gain (not used) |
|---|---|---|---|---|---|---|---|
| base | 135 / 27 | -0.017 | 0.808 | 0.915 | -0.0010 | True | -0.0057 |
| 0 pooled ceiling | 135 / 27 | -0.010 | 0.657 | 0.796 | -0.0038 | True | -0.0025 |
| a grid3 | 135 / 27 | +0.001 | 0.732 | 0.854 | -0.0035 | True | -0.0061 |
| b floor200 | 113 / 24 | +0.007 | 0.832 | 0.928 | -0.0069 | False | +0.0123 |
| c halves100 | 135 / 27 | -0.017 | 0.808 | 0.917 | -0.0010 | True | -0.0057 |
| a+b | 115 / 25 | +0.013 | 0.740 | 0.888 | +0.0027 | True | +0.0027 |
| a+c | 135 / 27 | +0.001 | 0.733 | 0.855 | -0.0035 | True | -0.0061 |
| b+c | 113 / 24 | +0.006 | 0.832 | 0.926 | -0.0067 | False | +0.0120 |
| a+b+c | 115 / 25 | +0.013 | 0.738 | 0.877 | +0.0027 | True | +0.0024 |

- Cortex: every option has an additive fraction below 1 (max donor 0.93), so the fractions above 1 were produced by the pooled design and the old Spearman-Brown ceiling, not by tile size, label floor or half-splits. The 200-cell floor options (b, a+b, b+c) fail (iii) on r (-0.015) and lose 22 of 135 folds (113 usable; 3 donors unusable).
- GBM, option 0 test: permuted-control gain after squares under per-fold own ceiling [-0.0143, -0.0063, -0.0173] and under the pooled ceiling [-0.008, -0.0063, -0.0087] (348 / 63 / 285 genes). Several exceed the pre-stated 0.005 in magnitude (negative: overfitting noise, no leak).
- DECISION: option 0 is NOT adopted (the GBM permuted control exceeds the pre-stated |gain| < 0.005 in some gene sets under both per-fold scorings, so the stated condition for adoption is not met); for the cortex choice among a-c the rule gives the base design (5x5 grid, 30-cell floor, 20 half-splits; 135 of 135 folds usable; passes (i)-(iii); least data loss). Applying the base design to GBM changes nothing: it is the sqrt-only per-fold scoring already in the main tables (GBM before/after: identical). Note that the GBM baseline itself (per fold, own ceiling) also exceeds 0.005 in magnitude on this control (negative, no leak), so the threshold is stricter than the paper baseline meets in GBM. Whether to relax the adoption threshold is the owner's call; the numbers above are all that is needed.

## Gain with its shuffled-columns control (results/gain_with_shuffled_control.csv)

Every interaction gain is reported beside the same gain with the pairwise product columns row-shuffled across cells (same folds), and the difference real minus shuffled. Script scripts/followup_h_tables.py; raw rows results/gbm_controls/ and results/cortex_exploratory/.

| tissue | scoring | units | genes | gain | gain shuffled | difference | difference positive |
|---|---|---|---|---|---|---|---|
| GBM | fold_own | 4 patients (mean over folds and seeds) | my63 | +0.0147 +/- 0.0070 (4) | -0.0001 (0) | +0.0148 +/- 0.0070 | 4 / 4 |
| GBM | fold_own | SNU21 folds (5; mean over seeds) | my63 | +0.0047 +/- 0.0018 (5) | -0.0000 (3) | +0.0047 +/- 0.0017 | 5 / 5 |
| GBM | fold_pooled | 4 patients (mean over folds and seeds) | my63 | +0.0137 +/- 0.0057 (4) | -0.0001 (1) | +0.0138 +/- 0.0058 | 4 / 4 |
| GBM | fold_pooled | SNU21 folds (5; mean over seeds) | my63 | +0.0052 +/- 0.0033 (5) | -0.0001 (2) | +0.0053 +/- 0.0033 | 5 / 5 |
| GBM | lopo (whole held-out patient) | 4 patients | my63 | -0.0156 +/- 0.0137 (0) | +0.0082 (3) | -0.0238 +/- 0.0090 | 0 / 4 |
| cortex neurons | fold_own | 27 donors | all140 | -0.0057 +/- 0.0102 (5) | -0.0005 (6) | -0.0052 +/- 0.0100 | 6 / 27 |
| cortex neurons | fold_pooled | 27 donors | all140 | -0.0025 +/- 0.0075 (9) | -0.0002 (10) | -0.0022 +/- 0.0074 | 9 / 27 |
| cortex neurons | lodo (held-out donor) | 27 donors | all140 | +0.0141 +/- 0.0113 (23) | +0.0041 (25) | +0.0100 +/- 0.0110 | 23 / 27 |

F6 on the net difference (GBM, lowfrac, alpha 1.0, 63 genes, per-fold own ceiling): within SNU21 the difference is positive in 5 of 5 folds (+0.0047, shuffled gain -0.0000), and in leave-one-patient-out the difference is positive in 0 of 4 patients (net -0.0238; shuffled columns alone give +0.0082). So F6 holds on the difference as on the raw gain: criterion 1 met, criterion 2 not met, the interaction term does not survive. Cortex LODO: +0.0141 (23 of 27) raw, +0.0041 (25 of 27) shuffled, +0.0100 net (23 of 27); exploratory, not called confirmed.

## Marker rules

Rule A (threshold, 91/24/25) is kept as committed and rule B (rank, 35/33/72) is a variant; no decision here (results/cortex_exploratory/grid.csv shows both).

## Not regenerated

- 01-03 (azizilab-sherlock / raw data). Depend on 03 and re-scored only (stored test r / sqrt of the stored per-fold ceiling = sqrt_only): results/sherlock_runs.csv, results/sherlock_fold0.csv, fractions in results/sherlock_v1_*.json (listed in ceiling_change.csv; json untouched). results/sherlock_paired_comparisons.csv (raw r) unchanged. scripts/03_sherlock.py is edited to call ceiling_bound but was not run.
- Left as committed (old formula, historical): results/pooled_probation/stage_d/gbm_*, gbm_snu21_ceiling_check.csv, ceiling_diagnosis.csv, ceiling_fix.md, decision_cortex.md, the stage D tables in results/pooled_probation/stage_d/ (their rerun is in results/pooled_probation/followup_stageD/), docs/ except the appended Outcome section, report/. 07 has no ceiling and was not rerun. results/cortex_exploratory* (step 3) were produced with pooled-ceiling variants and per-fold variants side by side and are unchanged.


## Adoption of per-fold predictions scored against the pooled ceiling (added 2026-12-18)

Rule, set by the owner on 2026-12-18 after seeing that the GBM permuted-expression null gains were negative (it replaces my earlier, stricter two-sided threshold |null gain| < 0.005): a within-donor / within-patient score is adopted for a tissue when the permuted-expression null gain after squares (fraction of ceiling) is not positive beyond +0.005 and the null r is under 0.02 in magnitude for all three models. Negative null gains are noise overfitting and are fine; leaks would show as positive null gains. Under this rule the within-donor score is: per-fold predictions (never crossing folds), scored against the donor's pooled ceiling (scoring name fold_pooled). The stitched score stays dropped.

Applied to numbers already computed (lowfrac, alpha 1.0; source results/permuted_control.csv), tissue / gene-set means:

| tissue | gene set | scoring | null gain after squares | max abs null r | passes (<= +0.005, < 0.02) |
|---|---|---|---|---|---|
| GBM | all348 | fold_own | -0.0143 | 0.0088 | pass |
| GBM | my63 | fold_own | -0.0063 | 0.0136 | pass |
| GBM | non285 | fold_own | -0.0173 | 0.0121 | pass |
| GBM | all348 | fold_pooled | -0.0080 | 0.0044 | pass |
| GBM | my63 | fold_pooled | -0.0063 | 0.0181 | pass |
| GBM | non285 | fold_pooled | -0.0087 | 0.0097 | pass |
| cortex neurons | A_focal | fold_own | -0.0006 | 0.0087 | pass |
| cortex neurons | A_other | fold_own | -0.0102 | 0.0124 | pass |
| cortex neurons | B_focal | fold_own | -0.0015 | 0.0028 | pass |
| cortex neurons | B_other | fold_own | -0.0086 | 0.0084 | pass |
| cortex neurons | all140 | fold_own | -0.0035 | 0.0086 | pass |
| cortex neurons | A_focal | fold_pooled | -0.0032 | 0.0077 | pass |
| cortex neurons | A_other | fold_pooled | -0.0023 | 0.0062 | pass |
| cortex neurons | B_focal | fold_pooled | -0.0081 | 0.0057 | pass |
| cortex neurons | B_other | fold_pooled | -0.0018 | 0.0087 | pass |
| cortex neurons | all140 | fold_pooled | -0.0032 | 0.0077 | pass |
| cortex neurons | A_focal | lodo | +0.0000 | 0.0179 | pass |
| cortex neurons | A_other | lodo | +0.0015 | 0.0040 | pass |
| cortex neurons | B_focal | lodo | -0.0018 | 0.0178 | pass |
| cortex neurons | B_other | lodo | +0.0004 | 0.0134 | pass |
| cortex neurons | all140 | lodo | -0.0002 | 0.0173 | pass |

Result at tissue / gene-set level: every row passes, for both fold_pooled (adopted) and fold_own (reference) and LODO. Largest positive null gain is +0.0015 (cortex LODO A_other); largest |null r| is 0.0181 (GBM my63, fold_pooled; cortex LODO A_focal 0.0179).

Not clean at the single-patient level (stated plainly, because the rule says any exceedance blocks adoption): for GBM fold_pooled the following single patients exceed +0.005 or reach |null r| >= 0.02:
- all348 SNU18 fold_pooled: null gain -0.0030, max |null r| 0.0327
- all348 SNU25 fold_pooled: null gain +0.0081, max |null r| 0.0060
- all348 SNU33 fold_pooled: null gain -0.0192, max |null r| 0.0382
- my63 SNU21 only fold_pooled: null gain -0.0239, max |null r| 0.0524
- my63 SNU25 fold_pooled: null gain +0.0260, max |null r| 0.0296
- my63 SNU33 fold_pooled: null gain -0.0203, max |null r| 0.0206
- non285 SNU21 only fold_pooled: null gain -0.0161, max |null r| 0.0244
- non285 SNU18 fold_pooled: null gain -0.0014, max |null r| 0.0404
- non285 SNU33 fold_pooled: null gain -0.0188, max |null r| 0.0453

SNU25 has a positive null gain for all three gene sets under fold_pooled (and for my63 under fold_own, +0.0215); the largest is my63 at +0.0260. That could be noise of one patient, but it has not been shown to be. Decision: adopted for cortex (all 27 donors average, all five marker sets, no positive null gain beyond +0.0015). For GBM adopted on the tissue / gene-set mean (all three gene sets pass) with the SNU25 exception flagged; if the owner reads the rule as per-patient, GBM is not adopted and GBM within-patient stays on the per-fold own-ceiling score. Per-donor cortex null gains also scatter in both directions (per_donor.csv); the mean passes.

From now on every within-donor / within-patient gain table prints the permuted-expression null gain beside the gain (results/gain_with_shuffled_control.csv, results/cortex_exploratory.md).

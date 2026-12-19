# Ceiling change: matched bound sqrt(2 rho / (1 + rho))

## What changed

- One function, sherlock_spatial/models.py `ceiling_bound(rho) = sqrt(2 rho / (1 + rho))` (rho = mean split-half correlation). `reliability(rho) = 2 rho / (1 + rho)` (the old ceiling) is kept only to report the stored Spearman-Brown value. Every script scores r / ceiling_bound.
- Within-donor / within-patient score (both tissues): the 5 block folds are stitched into one out-of-fold prediction per labelled cell (cells held in several folds: predictions averaged; never-held cells excluded); r and the ceiling are computed on those pooled cells and labels (200-cell floor per label, 50 half-splits). GBM: one pooled score per patient x seed (mean over 3 seeds); cortex: one per donor. Setting `within_pooled` = the reported score; setting `within` = per-fold r on the pooled labels (>= 30 held cells in the fold) divided by the pooled ceiling, used only for fold counts (F6) and fold sd.
- Leave-one-patient-out / leave-one-donor-out: whole held-out patient or donor, same bound, 50 half-splits. Label floor: GBM LOPO 30 cells (as committed), cortex LODO 200 cells (as the stage D follow-up).
- scripts 04, 05, 06, 08 and 09 regenerate their tables and figures; followup_d_cortex.py and followup_d_figures.py were re-run so the stage D tables use the same function (reference gene sets there are the OLD ones, as instructed). 03_sherlock.py was edited to use the same function but NOT run (needs azizilab-sherlock). 07 has no ceiling and was not re-run.
- results/ceiling_change.csv: every reported fraction, old (git origin/cortex-followup) next to new. 10709 rows, 9829 with an old counterpart; all 9829 differ. Built by scripts/10_ceiling_change.py.

## Headline (lowfrac, ridge alpha 1.0, contrast score)

| quantity | old | new |
|---|---|---|
| GBM additive, all348, within SNU21 | 0.906 | 0.955 |
| GBM additive, all348, LOPO mean of 4 | 0.703 | 0.694 |
| GBM additive, my63, within SNU21 | 0.839 | 0.931 |
| GBM additive, my63, LOPO mean of 4 | 0.534 | 0.523 |
| GBM additive, non285, within SNU21 | 0.917 | 0.958 |
| GBM additive, non285, LOPO mean of 4 | 0.737 | 0.728 |
| SEA-AD neurons all140 (08_seaad.py, committed old = per-fold), additive, within donor | 1.185 | 0.968 |
| SEA-AD neurons all140 (08_seaad.py, committed old = per-fold), additive, LODO | 0.873 | 0.772 |
| SEA-AD neurons all140 (08_seaad.py, committed old = per-fold), +squares, within donor | 1.205 | 0.986 |
| SEA-AD neurons all140 (08_seaad.py, committed old = per-fold), +squares, LODO | 0.892 | 0.787 |
| SEA-AD neurons all140 (08_seaad.py, committed old = per-fold), +squares+pairs, within donor | 1.195 | 1.029 |
| SEA-AD neurons all140 (08_seaad.py, committed old = per-fold), +squares+pairs, LODO | 0.906 | 0.801 |
| SEA-AD neurons all140 (stage D), additive, within donor | 1.104 | 0.968 |
| SEA-AD neurons all140 (stage D), additive, LODO | 0.868 | 0.772 |
| SEA-AD neurons all140 (stage D), +squares, within donor | 1.124 | 0.986 |
| SEA-AD neurons all140 (stage D), +squares, LODO | 0.884 | 0.787 |
| SEA-AD neurons all140 (stage D), +squares+pairs, within donor | 1.174 | 1.029 |
| SEA-AD neurons all140 (stage D), +squares+pairs, LODO | 0.901 | 0.801 |

GBM within-patient values rise (0.906 to 0.955 for 348 genes) although the bound is now lower: pooling the held-out blocks raises r by more than the matched bound lowers the score. LOPO values fall by about 0.01 (formula only). Cortex within-donor fractions fall from about 1.19 (08, per-fold) / 1.10 (stage D) to about 0.97.

## Check 1: fractions above 1

Old: 1598 of 7489 compared fractions above 1 (max 2.93). New: 437 of 8363 rows above 1 (max 1.38). Fractions above 1 remain; not hidden:
| table | n above 1 | max |
|---|---|---|
| results/f_items.csv (pooled out-of-fold rows) | 9 | 1.004 |
| results/f_items_seaad.csv | 22 | 1.104 |
| results/f_items_summary.csv (model fractions) | 1 | 1.001 |
| results/followup/f_items_seaad_followup.csv | 10 | 1.039 |
| results/followup/f_items_seaad_followup_folds.csv | 325 | 1.166 |
| results/followup/f_items_seaad_followup_folds_heldonce.csv | 67 | 1.382 |
| results/followup/f_items_seaad_followup_heldonce.csv | 3 | 1.021 |

- GBM headline (summary) fractions: none above 1 except one summary cell, avgcomp / 63 genes / alpha 0.1 / SNU25 +squares+pairs = 1.0006. Per-seed pooled rows above 1 are all +squares+pairs (c) rows, at most 1.004 (SNU18 / SNU25, mostly alpha 0.1). No fold-level GBM row exceeds 1.
- Cortex: the +squares+pairs model is above 1 within donor, in every gene set and control (neurons lowfrac all140 1.030 +- 0.034 over donors; the additive and +squares models are 0.968 and 0.986). Microglia within donor is above 1 for all three models (1.00 to 1.10; 19 donors scored). LODO is below 1 everywhere.
- Likely reason (not tested): in stitched out-of-fold scoring each cell's prediction comes from a model fitted on the other blocks of the same donor, and those cells also enter the pooled observed effects, so prediction error and observed noise are not independent as the half-split ceiling assumes; the richest model (c) benefits most. The fold-level rows of the stage D folds tables (up to 1.17, heldonce up to 1.38) are noisier single-fold values, and are above 1 in 392 of the stage D fold rows.
- Shuffled-neighborhood placebo baselines become strongly negative once stitched (about -0.58 of ceiling): a predictor that carries no neighbor information predicts each held block with the mean of the other blocks, which is anti-correlated with that block's own deviation; pooling folds exposes this. Placebo rows are not comparable to the old near-zero fold values.

## Check 2: gain sign changes

The matched bound divides every r by a positive number, so it cannot flip the sign of a gain when r is unchanged. Stage D re-run (same design as before, only the formula changes): 0 sign flips in 2 tables of gains (summary and per-donor, both heldonce variants). LOPO, LODO: 0 flips except microglia (below). The flips that exist all come from the design change (pooled out-of-fold cells, 200-cell label floor), 22 of 2340 gain rows compared:
- GBM, 6 rows, all in non-primary settings: metric frac_pooled (not the contrast score) and/or ridge alpha 0.1, within patient only: alpha 0.1 all348 SNU21 gain after squares (-0.0005 to +0.0010 fold-level, +0.0058 pooled), alpha 0.1 my63 SNU21 gain after squares (-0.0102 to +0.0059 pooled), alpha 0.1 and 1.0 my63 SNU33 gain of squares over additive (+0.0158 to -0.0104; +0.0147 to -0.0086, pooled), alpha 1.0 my63 SNU21 gain after squares in the pooled-r metric (-0.0030 to +0.0091 pooled). None is the F6 quantity (contrast, alpha 1.0, lowfrac): its sign is positive in all 5 SNU21 folds before and after.
- Nuclear refit: 1 row, non285 nuclear gain after squares, -0.0004 to +0.0003 (fold-level; the pooled gain is +0.0225).
- Cortex 08_seaad.py tables, neurons: gain after squares within donor, old per-fold -0.0099 (all140, lowfrac) to new +0.0432 (all 6 gene-set x control rows flip; the stage D stitched design already gave positive gains, so this is the per-fold to pooled design change; new 08 values agree with the stage D table). Microglia: 9 rows (within donor gain after squares, and LODO focal-marker rows), caused by the 200-cell floor leaving 19-20 scored donors and fewer labels.
- Other gains (+sq minus additive, +pairs minus +sq, LODO, LOPO, per-donor stage D): no sign change at the summary level.

## Check 3: F6 decision (GBM, lowfrac, alpha 1.0, 63 genes, contrast score)

- Within SNU21 gain after squares (fold-level): old +0.0049 (positive folds 5/5), new +0.0052 (positive folds 5/5); pooled out-of-fold gain (c minus b) +0.0221.
- LOPO gain after squares: SNU18 old -0.0318 new -0.0311; SNU21 old -0.0087 new -0.0085; SNU25 old -0.0230 new -0.0224; SNU33 old -0.0005 new -0.0005; positive in 0 of 4 (old 0 of 4).
- Criterion 1 (5 of 5 SNU21 folds): met. Criterion 2 (>= 3 of 4 patients): not met. DECISION: the interaction term does not survive. UNCHANGED.

## Check 4: SEA-AD summary rows (neurons, lowfrac, ridge alpha 1.0; regenerated by 08_seaad.py, new function; numbers only, no cortex decision)

| gene set | scope | additive | +squares | +squares+pairs | gain after squares (donors > 0) | gain sq over additive (donors > 0) |
|---|---|---|---|---|---|---|
| all140 (140) | within donor | 0.968 | 0.986 | 1.029 | +0.0432 (27/27) | +0.0180 (25/27) |
| all140 (140) | LODO | 0.772 | 0.787 | 0.801 | +0.0141 (23/27) | +0.0155 (20/27) |
| focal_markers (56) | within donor | 0.965 | 0.984 | 1.028 | +0.0442 (27/27) | +0.0182 (24/27) |
| focal_markers (56) | LODO | 0.756 | 0.772 | 0.786 | +0.0144 (22/27) | +0.0159 (21/27) |
| other_markers (70) | within donor | 0.972 | 0.990 | 1.029 | +0.0397 (27/27) | +0.0175 (26/27) |
| other_markers (70) | LODO | 0.795 | 0.810 | 0.823 | +0.0129 (23/27) | +0.0148 (20/27) |

These 08 gene sets are the committed data-driven tau = 0.3 sets (results/f_items_seaad_gene_sets.csv); the stage D tables (results/followup/) still use the old reference sets and were regenerated with the new function only.

## Coverage (results/ceiling_coverage.csv)

Fraction of labelled cells (labels + NTC) held out in at least one of the 5 block folds. These are the cells the pooled score and ceiling use.

| tissue | n rows | min | median | max |
|---|---|---|---|---|
| GBM | 24 | 0.729 | 0.862 | 0.985 |
| GBM_baselines | 2 | 0.855 | 0.856 | 0.856 |
| SEA-AD | 108 | 0.780 | 0.863 | 0.960 |

GBM rows are patient x seed x control (3 seeds; SNU18 0.80-0.96, SNU21 0.73-0.86, SNU25 0.74-0.89, SNU33 0.91-0.98); GBM_baselines = SNU21, stored block holdouts; SEA-AD rows are donor x focal type x control. Mean number of folds a covered cell is held out is in the table (cells held in several folds are averaged).

## Not regenerated

- 01-03 need the azizilab-sherlock library or raw data. Tables that depend on 03 and were only RE-SCORED (stored test r divided by sqrt of the stored per-fold Spearman-Brown ceiling; per-fold 30-cell ceiling, not the pooled out-of-fold ceiling because predictions were not stored): results/sherlock_runs.csv, results/sherlock_fold0.csv, and the fractions in results/sherlock_v1_*.json (re-scored value listed in ceiling_change.csv only; the json files are untouched). results/sherlock_paired_comparisons.csv holds raw r differences (no ceiling) and is unchanged. SHERLOCK fractions therefore use a different ceiling definition than the new linear-model fractions; compare raw r.
- results/followup/gbm_* and gbm_snu21_ceiling_check.csv, ceiling_diagnosis.csv, ceiling_fix.md, decision_cortex.md, and docs/ and report/: historical records under the old formula, left as committed. 07 (interaction genes, no ceiling) not re-run. Cortex figures written by 08 go to work/ (not committed).

# Within-donor ceiling: diagnosis and fix (followup stage C)

Data: results/followup/ceiling_diagnosis.csv (27 donors x 5 block folds + one pooled row per donor; neurons, lowfrac controls, the 08_seaad inputs; ceiling only, no model fit).
Code: scripts/followup_c_diagnose.py, sherlock_spatial/ceiling_followup.py (new; the committed sherlock_spatial/models.py ceiling is untouched).

## Cause
08_seaad.py scores each fold on the held-out 20% block only (about 5,500 cells, about 660 NTC cells, median 165 cells per label, 20 labels kept at the 30-cell floor) and computes the split-half ceiling on those cells.
Held-out cells per label are small, so each half-split label mean is noisy and the ceiling is low (mean 0.49, min 0.16; this reproduces ceiling_mean 0.491 in results/f_items_seaad.csv).
The model score r (0.565) is not noisy in the same way (it is fit on 80% of the donor), so r / ceiling = 1.19.
Hypotheses tested: (1) tiles/blocks too small and too few cells per label: supported. Only 7.8 of the labels have >= 200 held-out cells per fold; 22 of 135 folds have < 3 such labels.
(2) too few half-splits: not supported. 20 vs 100 halves: mean ceiling 0.490 vs 0.490 (per-fold differences < 0.01).
Same held-out cells, min 200 cells per label (100 halves): ceiling 0.67 per fold, but only 113 of 135 folds are usable and only 7.8 labels remain per fold.
Pooling the five held-out blocks per donor (all labelled donor cells; min 200 cells per label, 50 halves): ceiling 0.80 mean (min 0.60, max 0.91), 18 labels per donor, all 27 donors usable.
Note on scale (not changed): the Spearman-Brown value is the reliability of the observed contrast; the highest r a perfect predictor can reach is its square root (0.49 -> 0.70; pooled 0.80 -> 0.89).
sqrt values are saved in the table as ceil_sqrt_*. Applying it would also change the committed GBM fractions (SNU21 all348 ceiling 0.907 -> 0.952, additive fraction 0.906 -> about 0.86), so it is flagged for the owner, not applied.

## Fix chosen
Option 2, pooling tiles per donor, with min 200 held-out cells per label and 50 half-splits (both built in ceiling_followup.py: `keep_labels(min_cells)`, `ceilings_fixed(n_half)`, `ceiling_int`).
Why: it is the only option that keeps all 27 donors usable and gives a high ceiling; the per-fold min-200 option discards 16% of folds and most labels.
Procedure for stage D: for each donor, fit on the 5 training sets, stitch the five held-out predictions into one out-of-fold prediction for every labelled donor cell, compute effects, r, and the ceiling on those same cells and the same labels (min 200 cells per label), and score r / ceiling once per donor (so the within-donor unit is the donor, not donor x fold). No refit was done in stage C.
Expected effect on cortex within-donor fractions: ceiling goes 0.49 -> about 0.80, so the additive fraction falls from 1.185 to roughly 0.7 to 0.75 (0.565 / 0.80 = 0.71; r itself will change because labels and cells are pooled). The gain after squares is scored in the same units.

## GBM SNU21 check (results/followup/gbm_snu21_ceiling_check.csv; full runs in results/followup/gbm_*/f_items.csv, lowfrac, alpha 1.0, within SNU21, mean of 5 folds x 3 seeds)
| variant | all348 additive | my63 | non285 |
|---|---|---|---|
| committed (results/f_items_summary.csv) | 0.906 | 0.839 | 0.917 |
| rerun 30 cells, 20 halves | 0.906 | 0.839 | 0.917 |
| 30 cells, 50 halves | 0.906 | 0.840 | 0.917 |
| 200 cells, 50 halves | 0.870 | 0.780 | 0.883 |
50 half-splits leave the committed fractions unchanged to two decimals (my63 0.839 vs 0.840 is a rounding step of 0.0010). A 200-cell floor DOES change GBM (labels drop from 18.5 to 8.5 per fold), so the 200-cell floor is applied to the cortex analysis only; GBM results stay as committed.
The pooled per-donor ceiling applies to cortex only (GBM has 4 patients, high ceilings 0.90 to 0.98, fractions below 1).

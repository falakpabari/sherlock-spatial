# Cortex (SEA-AD MTG, neurons): exploratory grid, adopted within-donor score

## Status: EXPLORATORY. Nothing here is confirmatory.

All 27 donors are exploratory. The thresholds (neighbor fraction 0.10, label floors, control definition), the scoring (contrast r over a split-half ceiling) and the within-donor score were chosen after seeing these donors, some after seeing earlier results on them. The preregistration (docs/PREREGISTRATION_CORTEX.md) was written after the first exploratory run; its stitched within-donor score leaked and its verdict is withdrawn (Outcome section). No result below is called confirmed. The cortex data have been used for design choices, so they cannot be a held-out test of the interaction term.

## Set-up

- Neurons (excitatory + inhibitory) focal, 27 donors, controls lowfrac / avgcomp, ridge alpha 0.1 / 1.0, designs additive / +squares / +squares+pairs, 5 block folds (seed 0), matched bound ceiling sqrt(2rho/(1+rho)). Scripts: scripts/followup_e_cortex_exploratory.py (raw rows), scripts/followup_e_summary.py, scripts/followup_e_report.py. Gene sets: results/gene_sets_reference.csv cortex rows, rule A (91 focal / 24 other / 25 neither; same as stage D) and rule B (35 / 33 / 72).
- Within-donor score = ADOPTED score: per-fold predictions scored against the pooled ceiling (ceiling from the donor's held-out cells pooled over the 5 folds, 200-cell floor, 50 halves; fold r on the pooled labels with >= 30 cells in the fold, mean over folds). Predictions never cross folds. LODO = whole held-out donor, 200-cell floor, 50 halves, unchanged. The per-fold own-ceiling score (paper baseline before adoption) is shown for reference. The stitched out-of-fold score is dropped and kept only in results/pooled_probation/.
- Next to every gain: shuffled-columns control (pairwise product columns row-shuffled; gain of +sq+pairs-with-shuffled-products minus +sq), the net (real minus shuffled), and the permuted-expression null gain (expression rows permuted within donor; no real signal possible). Owner rule for the null: positive null gain must not exceed +0.005 and null |r| < 0.02; negative null gains are noise overfitting.

## Headline: all 140 genes, lowfrac, alpha 1.0

Gain after squares = score(+sq+pairs) minus score(+sq), fraction of ceiling, mean +/- sd over 27 donors (donors positive).

| scoring | additive | +squares | +sq+pairs | gain | shuffled-columns gain | net (gain minus shuffled) | permuted-expression null gain |
|---|---|---|---|---|---|---|---|
| LODO (held-out donor) | 0.772 | 0.787 | 0.801 | +0.0141 +/- 0.0113 (23/27) | +0.0041 (25/27) | +0.0100 +/- 0.0110 (23/27) | -0.0002 (12/27 > 0) |
| within donor, per fold vs pooled ceiling (ADOPTED) | 0.657 | 0.668 | 0.666 | -0.0025 +/- 0.0075 (9/27) | -0.0002 (10/27) | -0.0022 +/- 0.0074 (9/27) | -0.0032 (11/27 > 0) |
| within donor, per fold, own ceiling (reference) | 0.808 | 0.822 | 0.816 | -0.0057 +/- 0.0102 (5/27) | -0.0005 (6/27) | -0.0052 +/- 0.0100 (6/27) | -0.0035 (14/27 > 0) |

- LODO: a small positive gain; shuffled product columns reproduce about 29 percent of it (net about +0.010). Within donor (adopted): the gain after squares is NEGATIVE on average (about 9 of 27 donors positive); shuffled columns give about 0; the null gain is about -0.003, so the scoring does not leak. In this design, adding pairwise products does not help within donor.
- Fractions above 1: none. In every grid cell and scoring the mean fractions are below 1; the largest per-donor fraction (mean over folds) for any model is 0.979 for LODO, 0.975 for within-donor own ceiling, 0.844 for the adopted within-donor score. The earlier values above 1 came from the old Spearman-Brown ceiling and the stitched score.
- Permuted-expression rule: 60 of 60 grid cells (control x alpha x gene set x scoring) pass (max positive null gain +0.0016; max |null r| of the three models 0.0179). Per donor some individual donors exceed the limits (noise at one donor): see results/cortex_exploratory/per_donor.csv.

## Interaction-gene enrichment (E6 rerun; lowfrac, alpha 1.0)

Per-gene held-out R2 of +sq+pairs minus +sq (within: mean over folds, fold-level; LODO: held-out donor), mean over 27 donors; top 15 genes; one-sided hypergeometric test against 140 genes.

| setting | rule | set (size) | in top 15 | expected | p enrichment |
|---|---|---|---|---|---|
| within | A | focal (91) | 11 | 9.8 | 0.34 |
| within | A | other (24) | 2 | 2.6 | 0.77 |
| within | B | focal (35) | 3 | 3.8 | 0.78 |
| within | B | other (33) | 3 | 3.5 | 0.74 |
| lodo | A | focal (91) | 11 | 9.8 | 0.34 |
| lodo | A | other (24) | 1 | 2.6 | 0.95 |
| lodo | B | focal (35) | 2 | 3.8 | 0.93 |
| lodo | B | other (33) | 4 | 3.5 | 0.49 |

- within: per-gene delta R2 median -0.00015, max +0.00132, 44 of 140 genes above 0. The deltas are tiny (1e-3 of R2 or less). Top 5: SEMA3E, CUX2, NTNG2, RORB, LRRK1.

- lodo: per-gene delta R2 median +0.00012, max +0.00131, 110 of 140 genes above 0. The deltas are tiny (1e-3 of R2 or less). Top 5: ATRNL1, CBLN2, RBFOX1, DGKG, RORB.

No enrichment of focal or other-type markers under either rule (all p >= 0.22 for enrichment); 8 tests, none significant, no multiple-testing correction.

## Sensitivity grid (controls x alpha x marker set)

Gain after squares, mean +/- sd over donors (donors positive of 27); null = permuted-expression null gain; shuffled = shuffled-columns gain. Within = adopted score. Sets: all 140; rule A focal 91, other 24; rule B focal 35, other 33.

| control | alpha | gene set | within gain | within shuffled | within null | LODO gain | LODO shuffled | LODO net | LODO null |
|---|---|---|---|---|---|---|---|---|---|
| lowfrac | 0.1 | all140 | -0.0167 +/- 0.0114 (2) | -0.0004 | -0.0073 | +0.0141 +/- 0.0114 (23) | +0.0041 | +0.0100 (23) | -0.0001 |
| lowfrac | 0.1 | A_focal | -0.0158 +/- 0.0124 (2) | -0.0004 | -0.0086 | +0.0148 +/- 0.0126 (23) | +0.0041 | +0.0108 (22) | +0.0001 |
| lowfrac | 0.1 | A_other | -0.0162 +/- 0.0097 (0) | -0.0004 | -0.0022 | +0.0045 +/- 0.0058 (24) | +0.0030 | +0.0014 (20) | +0.0016 |
| lowfrac | 0.1 | B_focal | -0.0130 +/- 0.0111 (3) | -0.0003 | -0.0140 | +0.0107 +/- 0.0105 (23) | +0.0032 | +0.0075 (21) | -0.0018 |
| lowfrac | 0.1 | B_other | -0.0157 +/- 0.0107 (1) | -0.0005 | -0.0021 | +0.0121 +/- 0.0108 (23) | +0.0034 | +0.0087 (22) | +0.0005 |
| lowfrac | 1.0 | all140 | -0.0025 +/- 0.0075 (9) | -0.0002 | -0.0032 | +0.0141 +/- 0.0113 (23) | +0.0041 | +0.0100 (23) | -0.0002 |
| lowfrac | 1.0 | A_focal | -0.0019 +/- 0.0081 (9) | -0.0002 | -0.0032 | +0.0149 +/- 0.0125 (23) | +0.0041 | +0.0108 (22) | +0.0000 |
| lowfrac | 1.0 | A_other | -0.0037 +/- 0.0055 (6) | -0.0003 | -0.0023 | +0.0045 +/- 0.0058 (24) | +0.0030 | +0.0015 (20) | +0.0015 |
| lowfrac | 1.0 | B_focal | -0.0012 +/- 0.0073 (11) | -0.0002 | -0.0081 | +0.0107 +/- 0.0104 (23) | +0.0032 | +0.0075 (21) | -0.0018 |
| lowfrac | 1.0 | B_other | -0.0023 +/- 0.0078 (11) | -0.0003 | -0.0018 | +0.0121 +/- 0.0107 (24) | +0.0034 | +0.0087 (22) | +0.0004 |
| avgcomp | 0.1 | all140 | -0.0176 +/- 0.0112 (3) | -0.0002 | -0.0016 | +0.0102 +/- 0.0108 (21) | +0.0052 | +0.0050 (18) | +0.0007 |
| avgcomp | 0.1 | A_focal | -0.0169 +/- 0.0132 (3) | -0.0002 | -0.0004 | +0.0104 +/- 0.0123 (21) | +0.0055 | +0.0050 (17) | +0.0010 |
| avgcomp | 0.1 | A_other | -0.0168 +/- 0.0086 (0) | -0.0004 | -0.0040 | +0.0046 +/- 0.0056 (24) | +0.0033 | +0.0014 (17) | +0.0013 |
| avgcomp | 0.1 | B_focal | -0.0162 +/- 0.0118 (2) | -0.0000 | -0.0028 | +0.0062 +/- 0.0107 (19) | +0.0041 | +0.0021 (15) | -0.0006 |
| avgcomp | 0.1 | B_other | -0.0175 +/- 0.0099 (1) | -0.0003 | -0.0032 | +0.0098 +/- 0.0097 (23) | +0.0038 | +0.0061 (19) | +0.0004 |
| avgcomp | 1.0 | all140 | -0.0035 +/- 0.0073 (7) | -0.0001 | +0.0000 | +0.0102 +/- 0.0107 (21) | +0.0052 | +0.0051 (18) | +0.0007 |
| avgcomp | 1.0 | A_focal | -0.0030 +/- 0.0086 (6) | -0.0001 | +0.0015 | +0.0105 +/- 0.0121 (21) | +0.0054 | +0.0051 (17) | +0.0010 |
| avgcomp | 1.0 | A_other | -0.0042 +/- 0.0043 (6) | -0.0003 | -0.0032 | +0.0047 +/- 0.0056 (24) | +0.0032 | +0.0014 (17) | +0.0013 |
| avgcomp | 1.0 | B_focal | -0.0037 +/- 0.0078 (8) | -0.0000 | -0.0020 | +0.0063 +/- 0.0105 (20) | +0.0041 | +0.0022 (15) | -0.0007 |
| avgcomp | 1.0 | B_other | -0.0036 +/- 0.0067 (8) | -0.0002 | -0.0024 | +0.0098 +/- 0.0095 (23) | +0.0038 | +0.0061 (19) | +0.0004 |

- within donor (adopted): gain ranges -0.0176 to -0.0012 over the 20 cells; donors positive 0 to 11 of 27; shuffled-columns gain -0.0005 to -0.0000; net -0.0173 to -0.0011.

- LODO: gain ranges +0.0045 to +0.0149 over the 20 cells; donors positive 19 to 24 of 27; shuffled-columns gain +0.0030 to +0.0055; net +0.0014 to +0.0108.

## Earlier runs on the same donors (for comparison only)

| run | within-donor gain after squares | LODO gain after squares |
|---|---|---|
| old exploratory (08, per fold, own ceiling, old formula, committed) | -0.0099 | +0.0139 |
| step 3 first run (stitched out-of-fold, matched bound; leaks, in results/pooled_probation/) | +0.0432 | +0.0141 |
| this run, within = per fold vs pooled ceiling (adopted) | -0.0025 | +0.0141 |

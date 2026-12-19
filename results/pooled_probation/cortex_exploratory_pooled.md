# Cortex (SEA-AD MTG, neurons): exploratory rerun with the matched ceiling and reference gene sets

## Status: EXPLORATORY. Nothing here is confirmatory.

All 27 donors are exploratory. The thresholds (neighbor fraction 0.10, 200-cell label floor, control definition), the scoring (contrast r over a split-half ceiling) and the within-donor design (stitched out-of-fold cells, then the matched bound) were chosen after seeing these donors, some after seeing the earlier results on them. The preregistration (docs/PREREGISTRATION_CORTEX.md) was written after the exploratory run, and its within-donor scoring was designed after seeing the old within-donor result. No result below is called confirmed, and the preregistered decision rule is not applied here. The cortex data have been used for design choices, so they cannot be a held-out test of the interaction term.

## Set-up

- Neurons (excitatory + inhibitory) focal, 27 donors, lowfrac / avgcomp controls, ridge alpha 0.1 and 1.0, designs a additive, b +squares, c +squares+pairwise products. Within donor: 5 block folds, 1 seed. LODO: whole held-out donor. Script scripts/followup_e_cortex_exploratory.py (raw per-donor rows results/cortex_exploratory/raw_*.csv), summary scripts/followup_e_summary.py.
- Score: contrast r / ceiling_bound (sqrt of Spearman-Brown; sherlock_spatial/models.py). Within donor, the main score is the stitched out-of-fold score (200-cell floor, 50 halves, 'pooled'); LODO uses the held-out donor, 200-cell floor, 50 halves.
- Gene sets: results/gene_sets_reference.csv, cortex rows. Rule A (threshold 1.0 log2): focal 91, other 24, neither 25 (identical to the 91/24/25 split of stage D: checked, all 115 genes agree). Rule B (rank, top 10 per type): focal 35, other 33, neither 72, included as a second marker-set variant. Which rule to adopt is not decided here.

## Headline: all 140 genes, lowfrac, alpha 1.0

Gain after squares = score(+squares+pairs) minus score(+squares), in fraction of ceiling; mean +/- sd over donors; donors positive of 27.

| scoring | additive | +squares | +sq+pairs | gain after squares | donors positive | shuffled-pairs gain (donors positive) |
|---|---|---|---|---|---|---|
| LODO (held-out donor) | 0.772 | 0.787 | 0.801 | +0.0141 +/- 0.0113 | 23 / 27 | +0.0041 (25) |
| within donor, (iii) pooled out-of-fold r / pooled ceiling | 0.968 | 0.986 | 1.029 | +0.0432 +/- 0.0162 | 27 / 27 | -0.0000 (14) |
| within donor, (iii) on cells held out exactly once | 0.952 | 0.972 | 1.014 | +0.0426 +/- 0.0257 | 27 / 27 | -0.0001 (15) |
| within donor, (ii) per fold r / pooled ceiling | 0.657 | 0.668 | 0.666 | -0.0025 +/- 0.0075 | 9 / 27 | -0.0002 (10) |
| within donor, (i) per fold r / that fold own ceiling (old design) | 0.808 | 0.822 | 0.816 | -0.0057 +/- 0.0102 | 5 / 27 | -0.0005 (6) |

LODO gain after squares is positive in 23 of 27 donors, but 25 of 27 donors also gain from adding row-shuffled product columns (mean +0.0041, about 29 percent of the real gain), so about +0.010 of the +0.014 is above what shuffled columns give. Reading: a small LODO gain, partly not interaction. It is exploratory.

## Diagnostic: is the pooled within-donor design biased toward complex models? YES.

The three within-donor scorings disagree on the sign of the gain: (i) -0.0057 (5 of 27 positive), (ii) -0.0025 (9 of 27), (iii) +0.0432 (27 of 27). Same models, same folds.
Control 1, shuffled pairs (product columns permuted among training cells and, separately, among held-out cells; LODO: within each donor): pooled gain -0.0000 (14 of 27 positive); fold gains about 0. So noise columns do not inflate the pooled score. This control alone would have passed the pooled design.
Control 2 (the decisive one), expression rows permuted among the cells of each donor, labels and neighbor features kept, so no model can have a real signal. Raw contrast r, mean over donors, all 140 genes, lowfrac, alpha 1.0 (the ceiling is meaningless here):

| scoring | additive r | +squares r | +sq+pairs r | r gain after squares | donors positive |
|---|---|---|---|---|---|
| LODO (held-out donor) | -0.017 | -0.015 | -0.015 | -0.0006 +/- 0.0104 | 12 / 27 |
| within donor, (iii) pooled out-of-fold r / pooled ceiling | +0.370 | +0.396 | +0.600 | +0.2040 +/- 0.0248 | 27 / 27 |
| within donor, (iii) on cells held out exactly once | +0.327 | +0.352 | +0.526 | +0.1736 +/- 0.0304 | 27 / 27 |
| within donor, (ii) per fold r / pooled ceiling | +0.006 | +0.008 | +0.005 | -0.0026 +/- 0.0155 | 11 / 27 |
| within donor, (i) per fold r / that fold own ceiling (old design) | +0.007 | +0.009 | +0.007 | -0.0020 +/- 0.0127 | 14 / 27 |

Plain answer: with no signal at all, stitched out-of-fold scoring gives r of 0.37 (additive), 0.40 (+squares) and 0.60 (+squares+pairs), and a 'gain after squares' of +0.20 in all 27 donors. Per-fold scoring and LODO give about 0 (+/- 0.01). The pooled design leaks: each cell's prediction comes from a model fitted on the other blocks, and those cells' expression also enters the pooled observed label means. Labels are functions of the neighbor features, so a flexible model can reproduce the label means of the training cells, which are noise-shared with the pooled observed effect; the richest model profits most. Averaging overlapping predictions is not the cause (cells held exactly once behave the same). The within-donor 'survives' result (27 of 27 positive, gain +0.043) and the fractions above 1 come from this and should not be trusted. The LODO design is not affected (null r about -0.015, gain -0.0006).
The same bias applies to the GBM within-patient pooled scores reported in results/ceiling_change.md (not tested there; the GBM F6 decision uses per-fold gains and LODO and is unaffected in sign).

## Fractions of ceiling above 1

Within donor, stitched scoring only: +squares+pairs is above 1 in every control x alpha x gene-set cell (mean 1.02 to 1.04), the +squares model in 2 and the additive model in 0 of the 20 within-pooled cells; max mean fraction 1.045. Per-fold scorings (i), (ii) and LODO are below 1 everywhere (max 0.904); the held-exactly-once stitched variant also exceeds 1 (max 1.030). Given the leakage above, the above-1 values are an artifact of the pooled design, not a sign that the ceiling is too low.

## Interaction-gene enrichment (E6 rerun; lowfrac, alpha 1.0)

Per gene: held-out R2 of +squares+pairs minus R2 of +squares, per donor (within: mean over folds, fold-level so no pooled leakage; LODO: held-out donor), averaged over 27 donors. Top 15 genes; hypergeometric test (one-sided, enrichment) against 140 genes.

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

- within: per-gene delta R2 median -0.00015, max +0.00132, 44 of 140 genes above 0. The deltas are tiny (about 1e-3 of R2 or less). Top 5: SEMA3E, CUX2, NTNG2, RORB, LRRK1.

- lodo: per-gene delta R2 median +0.00012, max +0.00131, 110 of 140 genes above 0. The deltas are tiny (about 1e-3 of R2 or less). Top 5: ATRNL1, CBLN2, RBFOX1, DGKG, RORB.

No enrichment of focal (91/140) or other-type (24/140) markers in the top 15 under either rule (all p > 0.3); the 11 of 15 focal genes expected is 9.8. Multiple testing is not corrected (8 tests, none significant).

## Sensitivity grid (controls x alpha x marker set)

Gain after squares, mean +/- sd over donors (donors positive of 27). Within donor shown for the stitched score (iii, biased, see above) and the per-fold score with pooled ceiling (ii); LODO unbiased. Set sizes: all 140; A focal 91, A other 24; B focal 35, B other 33.

| control | alpha | gene set | within (iii) pooled | within (ii) per fold | LODO | LODO shuffled-pairs gain |
|---|---|---|---|---|---|---|
| lowfrac | 0.1 | all140 | +0.0520 +/- 0.0226 (27) | -0.0167 +/- 0.0114 (2) | +0.0141 +/- 0.0114 (23) | +0.0041 (25) |
| lowfrac | 0.1 | A_focal | +0.0526 +/- 0.0249 (27) | -0.0158 +/- 0.0124 (2) | +0.0148 +/- 0.0126 (23) | +0.0041 (24) |
| lowfrac | 0.1 | A_other | +0.0382 +/- 0.0186 (27) | -0.0162 +/- 0.0097 (0) | +0.0045 +/- 0.0058 (24) | +0.0030 (27) |
| lowfrac | 0.1 | B_focal | +0.0431 +/- 0.0222 (27) | -0.0130 +/- 0.0111 (3) | +0.0107 +/- 0.0105 (23) | +0.0032 (24) |
| lowfrac | 0.1 | B_other | +0.0495 +/- 0.0246 (27) | -0.0157 +/- 0.0107 (1) | +0.0121 +/- 0.0108 (23) | +0.0034 (27) |
| lowfrac | 1.0 | all140 | +0.0432 +/- 0.0162 (27) | -0.0025 +/- 0.0075 (9) | +0.0141 +/- 0.0113 (23) | +0.0041 (25) |
| lowfrac | 1.0 | A_focal | +0.0437 +/- 0.0180 (27) | -0.0019 +/- 0.0081 (9) | +0.0149 +/- 0.0125 (23) | +0.0041 (24) |
| lowfrac | 1.0 | A_other | +0.0313 +/- 0.0134 (27) | -0.0037 +/- 0.0055 (6) | +0.0045 +/- 0.0058 (24) | +0.0030 (27) |
| lowfrac | 1.0 | B_focal | +0.0355 +/- 0.0163 (27) | -0.0012 +/- 0.0073 (11) | +0.0107 +/- 0.0104 (23) | +0.0032 (24) |
| lowfrac | 1.0 | B_other | +0.0404 +/- 0.0170 (27) | -0.0023 +/- 0.0078 (11) | +0.0121 +/- 0.0107 (24) | +0.0034 (27) |
| avgcomp | 0.1 | all140 | +0.0503 +/- 0.0231 (27) | -0.0176 +/- 0.0112 (3) | +0.0102 +/- 0.0108 (21) | +0.0052 (27) |
| avgcomp | 0.1 | A_focal | +0.0512 +/- 0.0259 (27) | -0.0169 +/- 0.0132 (3) | +0.0104 +/- 0.0123 (21) | +0.0055 (27) |
| avgcomp | 0.1 | A_other | +0.0362 +/- 0.0169 (27) | -0.0168 +/- 0.0086 (0) | +0.0046 +/- 0.0056 (24) | +0.0033 (27) |
| avgcomp | 0.1 | B_focal | +0.0393 +/- 0.0213 (27) | -0.0162 +/- 0.0118 (2) | +0.0062 +/- 0.0107 (19) | +0.0041 (27) |
| avgcomp | 0.1 | B_other | +0.0457 +/- 0.0229 (27) | -0.0175 +/- 0.0099 (1) | +0.0098 +/- 0.0097 (23) | +0.0038 (27) |
| avgcomp | 1.0 | all140 | +0.0426 +/- 0.0166 (27) | -0.0035 +/- 0.0073 (7) | +0.0102 +/- 0.0107 (21) | +0.0052 (27) |
| avgcomp | 1.0 | A_focal | +0.0435 +/- 0.0190 (27) | -0.0030 +/- 0.0086 (6) | +0.0105 +/- 0.0121 (21) | +0.0054 (27) |
| avgcomp | 1.0 | A_other | +0.0305 +/- 0.0121 (27) | -0.0042 +/- 0.0043 (6) | +0.0047 +/- 0.0056 (24) | +0.0032 (27) |
| avgcomp | 1.0 | B_focal | +0.0337 +/- 0.0162 (27) | -0.0037 +/- 0.0078 (8) | +0.0063 +/- 0.0105 (20) | +0.0041 (27) |
| avgcomp | 1.0 | B_other | +0.0386 +/- 0.0159 (27) | -0.0036 +/- 0.0067 (8) | +0.0098 +/- 0.0095 (23) | +0.0038 (27) |

- LODO: gain ranges +0.0045 to +0.0149 across the 20 cells; donors positive 19 to 24 of 27.

- within (iii): gain ranges +0.0305 to +0.0526 across the 20 cells; donors positive 27 to 27 of 27.

- within (ii): gain ranges -0.0176 to -0.0012 across the 20 cells; donors positive 0 to 11 of 27.

## Old exploratory run vs stage D vs this run (neurons, all 140 genes, lowfrac, alpha 1.0)

| run | within-donor gain after squares | LODO gain after squares | within additive / +sq / +sq+pairs | LODO additive |
|---|---|---|---|---|
| old exploratory 08, per-fold ceiling, committed | -0.0099 | +0.0139 | 1.185 / 1.205 / 1.195 | 0.873 |
| stage D, stitched, Spearman-Brown, old gene sets (committed) | +0.0502 | +0.0160 | 1.104 / 1.124 / 1.174 | 0.868 |
| this run, stitched (iii), matched bound | +0.0432 | +0.0141 | 0.968 / 0.986 / 1.029 | 0.772 |
| this run, per fold own ceiling (i), matched bound | -0.0057 | same | 0.808 / 0.822 / 0.816 | |

The old per-fold design (-0.0099, per fold with its own ceiling) agrees in sign with design (i)/(ii) here; the stitched designs (stage D and this run) give about +0.04, which the null control shows is leakage. The matched bound changes fractions but not the sign of any gain.

## Decisions for Lingting

1. Do not use the stitched within-donor score as evidence for or against the interaction term in cortex (nor for GBM within patient without the same null check). Candidates: per-fold scoring with the pooled ceiling, or per-fold scoring only; or a leak-free pooled estimator (e.g. effects from held-out cells only).
2. The preregistered within-donor criterion (docs/PREREGISTRATION_CORTEX.md, criterion 2) rests on that score; it would need to be redefined. LODO alone gives a small positive gain (+0.014, 23 of 27) of which about 29 percent is reproduced by shuffled product columns.
3. Gene-set rule A (91/24/25) or B (35/33/72): not decided here; the grid shows both.

# Cortex interaction-term test: decision (followup stage D)

Preregistration: docs/PREREGISTRATION_CORTEX.md, commit ac7ec14fe8e27b9802261ccbc2f6c0a9e8702044 (pushed before this run). Code: scripts/followup_d_cortex.py, sherlock_spatial/ceiling_followup.py. Run date 2026-12-19.
Run as preregistered: neurons focal; 27 donors; lowfrac controls; ridge alpha 1.0; designs a / b / c; contrast r; gene sets all 140 (decision), reference focal 91 and other 24 (secondary); within donor = 5 block folds (seed 0) stitched into one
out-of-fold prediction per donor, ceiling on those same cells (>= 200 cells per label, 50 half-splits); LODO = held-out donor with the same ceiling. Table: results/followup/f_items_seaad_followup.csv; per-donor gains: f_items_seaad_followup_per_donor.csv.

## Decision (rule applied literally; neurons, all 140 genes, lowfrac, alpha 1.0; gain = score(c) minus score(b), fraction of ceiling)

| criterion | threshold | observed | met |
|---|---|---|---|
| 1. LODO: donors with positive gain after squares | >= 20 of 27 | 23 of 27 (+0.0160 +/- 0.0135, positive 23 of 27) | yes |
| 2. Within donor: donors with positive gain after squares | >= 20 of 27 | 27 of 27 (+0.0502 +/- 0.0226, positive 27 of 27) | yes |

**Verdict: the interaction term survives for cortex under the preregistered rule** (both criteria met). It is not a clean confirmatory result: see Disclosure and Caveats.

## F4 gain after squares (mean +/- sd over donors; donors positive of 27)
| gene set | within donor | LODO |
|---|---|---|
| all 140 (decision) | +0.0502 +/- 0.0226, positive 27 of 27 | +0.0160 +/- 0.0135, positive 23 of 27 |
| focal markers 91 (secondary) | +0.0507 +/- 0.0257, positive 27 of 27 | +0.0169 +/- 0.0150, positive 23 of 27 |
| other-type markers 24 (secondary) | +0.0357 +/- 0.0178, positive 27 of 27 | +0.0050 +/- 0.0068, positive 24 of 27 |

## Fraction of ceiling (additive / +squares / +squares+pairs), all 140 genes, lowfrac, alpha 1.0
- Within donor (pooled ceiling mean 0.782): 1.104 / 1.124 / 1.174. Still ABOVE 1: the pooled ceiling did not bring within-donor fractions below 1 (it was 1.185 / 1.205 / 1.195 in the exploratory run).
- LODO (ceiling mean 0.799): 0.868 / 0.884 / 0.901 (below 1).
- Why within donor is still above 1: r (0.85 to 0.91 pooled) exceeds the Spearman-Brown reliability (0.78). The reliability is the ceiling for the correlation between two noisy contrasts; the most a perfect predictor can reach against one noisy contrast is its square root (0.78 -> 0.88), which would put the additive and +squares fractions near 0.97 to 1.0 and the +pairs fraction near 1.03. That correction was NOT applied (it would also change committed GBM fractions; flagged to the owner in stage C). The decision uses differences of scores on one scale, so the gain count does not depend on the ceiling level; the absolute within-donor fractions should not be read as a fraction of a true limit.

## Sensitivity analyses (not decision criteria; all 140 genes, gain after squares; run: avgcomp control at alpha 1.0, and lowfrac at alpha 0.1; avgcomp x alpha 0.1 not run)
| run | within donor gain | LODO gain |
|---|---|---|
| avgcomp, alpha 1.0 | +0.0495 +/- 0.0234, positive 27 of 27 | +0.0116 +/- 0.0130, positive 21 of 27 |
| lowfrac, alpha 0.1 | +0.0607 +/- 0.0311, positive 27 of 27 | +0.0160 +/- 0.0136, positive 23 of 27 |
| post hoc check: lowfrac, alpha 1.0, only cells held out in exactly one fold (no averaging of overlapping folds; 60 percent of cells) | +0.0534 +/- 0.0498, positive 27 of 27 | (LODO identical to primary) |
The held-once check was added after seeing the main result, to test whether averaging predictions of cells held out in several folds (1.41 times on average, 88 percent of cells covered) favours the larger model; the gain does not shrink, so it does not. Files: *_heldonce.csv.

## Exploratory run for comparison (scripts/08_seaad.py, data-driven 56 / 70 gene sets, per-fold ceiling; results/f_items_seaad.csv; EXPLORATORY, seen before the preregistration)
- all 140 genes, within donor: additive/+sq/+pairs fractions 1.185 / 1.205 / 1.195; gain -0.0099 +/- 0.0171, positive 6 of 27.
- all 140 genes, LODO: fractions 0.873 / 0.892 / 0.906; gain +0.0139 +/- 0.0142, positive 23 of 27.
- LODO is essentially reproduced (23 of 27 positive both times; same gain +0.016 vs +0.014). Within donor, the answer flipped from 6 of 27 positive (mean -0.010) to 27 of 27 (mean +0.050) once the ceiling/scoring was changed to pooled out-of-fold, so the within-donor criterion is met only under the new scoring, which was designed after the exploratory result.

## Caveats and disclosure
- Not a clean confirmatory test (preregistration Disclosure): the threshold of 20 of 27 was set after seeing 23 of 27 in LODO, which is the same result reproduced here.
- The within-donor change comes from the scoring definition (pooled out-of-fold r on 88 percent of donor cells, labels with >= 200 cells) as much as from the ceiling; the per-fold within-donor analysis of the exploratory run is not directly comparable.
- Gain size is small in absolute terms (LODO +0.016 of ceiling; pairs add few points of r), and 4 of 27 donors are negative in LODO.
- Within-donor held-out blocks overlap across folds for about 40 percent of covered cells, and coverage is 88 percent (min 79 percent); coverage is in holdout_coverage.csv.

## Deviations
None from the preregistered procedure. Interpretation choices the preregistration left open: cells held out in several folds use the averaged prediction; cells never held out (12 percent) are excluded; an extra post-hoc robustness run (held-once) and the unavoidable avgcomp-at-alpha-0.1 omission are listed above. Microglia was not run.

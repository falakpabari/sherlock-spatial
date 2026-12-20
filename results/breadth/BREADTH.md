# Breadth suite: results for the datasets run so far (SEA-AD MTG, Zenodo 16703438)

Preregistration: docs/PREREGISTRATION_BREADTH.md (commit 93b2748 when the runs started; later commits ccfe697 and 351ebab amend NSCLC, melanoma and Huntington only and change no cortex rule). Gene-set files: results/gene_sets_reference.csv (last commit 39727c0, sha256 cf7f7b24...), results/gene_sets_confirmatory_zenodo16703438.csv (last commit 16c2bc3, sha256 c64605a2...). Status: exploratory (see the preregistration). Per tissue, claims are never pooled. NSCLC (He 2022), melanoma and Huntington are not run here.

## Summary table

Fractions of ceiling: direction A = R2 over the Spearman-Brown reliability (4480 pipeline, DM head); direction B = contrast r over its square root (4762 suite, ridge alpha 1.0, lowfrac), additive fraction = score(a) / score(c); w = within-sample, L = leave-one-sample-out. Unit = donor. Zenodo's confirmatory PASS (docs/PREREGISTRATION_CONFIRMATORY.md) is a record under its own rule (no permuted-expression null); the breadth rule scores both nulls.

| dataset | units | within | placebo (p) | across (LOSO) | loss (points) | context recovery | additive fraction w / L | gain after squares w / L | shuffled null w / L | permuted null w / L |
|---|---|---|---|---|---|---|---|---|---|---|
| SEA-AD | 27 | 0.301 | -0.040 (0.010) | 0.197 | 10.4 | 4.91 | 0.987 / 0.963 | -0.0025 / +0.0141 | -0.0002 / +0.0041 | -0.0032 / -0.0002 |
| Zenodo | 8 | 0.447 | -0.039 (0.010) | 0.318 | 12.9 | 2.97 | 0.977 / 0.966 | -0.0045 / +0.0036 | -0.0001 / +0.0001 | -0.0031 / +0.0038 |

Sparse survey (direction A, fraction of ceiling, LOSO + rings from labelled cells only): SEA-AD 10% 0.409, 3% 0.289, 1% 0.238; Zenodo 10% 0.494, 3% 0.392, 1% 0.351

![summary](summary_figure.png)

## Claim verdicts

| dataset (units) | 1 contact-scale signal | 2 district-scale loss | 3 additive | 4 no transferable interaction |
|---|---|---|---|---|
| SEA-AD (27 donors) | holds | holds | holds | holds |
| Zenodo (8 donors) | holds | holds | holds | holds |

## SEA-AD MTG (MERFISH, 140 genes)

Units: 27 donors (69 sections, 684,807 focal neurons). Focal = neurons.

1. Contact-scale signal within a sample (A): **holds**. Within fraction 0.301; placebo (composition rows shuffled among the focal cells of each section, 100 shuffles) mean -0.040, sd 0.001, max -0.037; 0 of 100 placebo fractions >= the real one; p = 0.0099.
2. District-scale loss across samples (A): **holds**. LOSO 0.197; loss 10.4 points (rule: >= 10); loss >= 10 points in 8 of 27 donors; per-donor loss median 0.1 points. Post hoc, not part of the rule: without the donor with the largest loss (H21.33.028, LOSO -1.99) the mean loss is 3.6 points.
3. Additive to within a few percent (B, within-sample scoring): **holds**. Fractions a / b / c = 0.6569 / 0.6682 / 0.6657; gain after squares -0.0025 (positive in 9 of 27 donors; rule: < 0.03 or fails a null); shuffled-columns null gain -0.0002 (gain minus null -0.0022; passes: False); permuted-expression null gain -0.0032 (gain minus null +0.0008; passes: False); net -0.0022. Null adoption (null gain <= +0.005 and |mean null r| < 0.02 per model): True (null gain -0.0032, max |mean null r| 0.0077; reading with mean of |r| over donors: max 0.0194, adopted True).
4. No transferable interaction (B, LOSO): **holds**. Fractions a / b / c = 0.7716 / 0.7872 / 0.8013; gain after squares +0.0141 (positive in 23 of 27 donors); shuffled-columns null gain +0.0041 (gain minus null +0.0100; passes: True); permuted-expression null gain -0.0002 (gain minus null +0.0143; passes: True); net +0.0100.

Reported, not entering any claim: context recovery 4.91 (oracle rings 0.709; per-donor range 1.15 to 9.50 over 11 donors with loss >= 3 points; a value above 1 means LOSO with oracle rings scores above the within-sample expression-only model); sparse survey LOSO fraction 10% 0.409, 3% 0.289, 1% 0.238 (labelled-cell counts per 100 um disc in seaad/A_survey_disc_counts.csv). Additive fraction (a over c): within 0.987, LOSO 0.963.
Interaction genes (top 15 by held-out per-gene R2 gain of c over b; one-sided hypergeometric enrichment p against the base rate; descriptive): within rule A focal 11/15 (expected 9.8) p=0.341; within rule A other 2/15 (expected 2.6) p=0.772; within rule B focal 3/15 (expected 3.8) p=0.779; within rule B other 3/15 (expected 3.5) p=0.738; LOSO rule A focal 11/15 (expected 9.8) p=0.341; LOSO rule A other 1/15 (expected 2.6) p=0.950; LOSO rule B focal 2/15 (expected 3.8) p=0.931; LOSO rule B other 4/15 (expected 3.5) p=0.491.

## Zenodo 16703438 (Xenium, 366 genes)

Units: 8 donors (16 sections, 272,469 focal neurons). Focal = neurons.

1. Contact-scale signal within a sample (A): **holds**. Within fraction 0.447; placebo (composition rows shuffled among the focal cells of each section, 100 shuffles) mean -0.039, sd 0.001, max -0.035; 0 of 100 placebo fractions >= the real one; p = 0.0099.
2. District-scale loss across samples (A): **holds**. LOSO 0.318; loss 12.9 points (rule: >= 10); loss >= 10 points in 4 of 8 donors; per-donor loss median 10.9 points. Post hoc, not part of the rule: without the donor with the largest loss (304, LOSO 0.41) the mean loss is 11.3 points.
3. Additive to within a few percent (B, within-sample scoring): **holds**. Fractions a / b / c = 0.7306 / 0.7523 / 0.7478; gain after squares -0.0045 (positive in 0 of 8 donors; rule: < 0.03 or fails a null); shuffled-columns null gain -0.0001 (gain minus null -0.0043; passes: False); permuted-expression null gain -0.0031 (gain minus null -0.0013; passes: False); net -0.0043. Null adoption (null gain <= +0.005 and |mean null r| < 0.02 per model): True (null gain -0.0031, max |mean null r| 0.0139; reading with mean of |r| over donors: max 0.0205, adopted False).
4. No transferable interaction (B, LOSO): **holds**. Fractions a / b / c = 0.8377 / 0.8637 / 0.8673; gain after squares +0.0036 (positive in 7 of 8 donors); shuffled-columns null gain +0.0001 (gain minus null +0.0034; passes: False); permuted-expression null gain +0.0038 (gain minus null -0.0002; passes: False); net +0.0034.

Reported, not entering any claim: context recovery 2.97 (oracle rings 0.700; per-donor range 1.49 to 10.08 over 8 donors with loss >= 3 points; a value above 1 means LOSO with oracle rings scores above the within-sample expression-only model); sparse survey LOSO fraction 10% 0.494, 3% 0.392, 1% 0.351 (labelled-cell counts per 100 um disc in zenodo/A_survey_disc_counts.csv). Additive fraction (a over c): within 0.977, LOSO 0.966.
Interaction genes (top 15 by held-out per-gene R2 gain of c over b; one-sided hypergeometric enrichment p against the base rate; descriptive): within rule A focal 13/15 (expected 7.5) p=0.003; within rule A other 0/15 (expected 3.4) p=1.000; within rule B focal 6/15 (expected 2.8) p=0.041; within rule B other 0/15 (expected 2.2) p=1.000; LOSO rule A focal 12/15 (expected 7.5) p=0.016; LOSO rule A other 0/15 (expected 3.4) p=1.000; LOSO rule B focal 4/15 (expected 2.8) p=0.297; LOSO rule B other 0/15 (expected 2.2) p=1.000.

## Why the Zenodo confirmatory PASS and the breadth verdict differ

The confirmatory rule asked only that the LOSO gain after squares be positive in >= 6 of 8 donors with a positive net over the shuffled-columns null (7 of 8, net +0.0034: PASS); the breadth rule also requires the gain to exceed the permuted-expression null (+0.0038 against the real +0.0036) and the shuffled-columns null by more than +0.005, so the same numbers fail both nulls and claim 4 reads as holding (and the gain is below 0.03 in any case).

Files: per-dataset README.md, A_*.csv (direction A), B_*.csv (direction B), interaction_*.csv; DEVIATIONS.md and issues.md in this folder.

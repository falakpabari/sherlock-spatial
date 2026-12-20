# Breadth suite: results for the datasets run so far (SEA-AD MTG, Zenodo 16703438, SIMVI melanoma)

Preregistration: docs/PREREGISTRATION_BREADTH.md (commit 93b2748 when the runs started; later commits ccfe697 and 351ebab amend NSCLC, melanoma and Huntington only and change no cortex rule). Gene-set files: results/gene_sets_reference.csv (last commit 39727c0, sha256 cf7f7b24...), results/gene_sets_confirmatory_zenodo16703438.csv (last commit 16c2bc3, sha256 c64605a2...). Status: exploratory (see the preregistration). Per tissue, claims are never pooled. Melanoma was run later (gene-set commit bb6ff35, before any melanoma fit). NSCLC (He 2022) and Huntington (pending) are not run here.

## Summary table

Fractions of ceiling: direction A = R2 over the Spearman-Brown reliability (4480 pipeline, DM head); direction B = contrast r over its square root (4762 suite, ridge alpha 1.0, lowfrac), additive fraction = score(a) / score(c); w = within-sample, L = leave-one-sample-out. Unit = donor (melanoma: patient). LOSO scoring: SEA-AD and Zenodo are scored on the 5 held block tiles of the held-out unit; melanoma on all focal cells of the held-out unit (the preregistration text, primary) with the 5-tile value in brackets (DEVIATIONS.md). Melanoma direction B has no unit with a valid score (no neighbour label reaches the preregistered cell floor), so its columns are n/a. Huntington is pending. Zenodo's confirmatory PASS (docs/PREREGISTRATION_CONFIRMATORY.md) is a record under its own rule (no permuted-expression null); the breadth rule scores both nulls.

| dataset | units | within | placebo (p) | across (LOSO) | loss (points) | context recovery | additive fraction w / L | gain after squares w / L | shuffled null w / L | permuted null w / L |
|---|---|---|---|---|---|---|---|---|---|---|
| SEA-AD | 27 | 0.301 | -0.040 (0.010) | 0.197 | 10.4 | 4.91 | 0.987 / 0.963 | -0.0025 / +0.0141 | -0.0002 / +0.0041 | -0.0032 / -0.0002 |
| Zenodo | 8 | 0.447 | -0.039 (0.010) | 0.318 | 12.9 | 2.97 | 0.977 / 0.966 | -0.0045 / +0.0036 | -0.0001 / +0.0001 | -0.0031 / +0.0038 |
| Melanoma | 11 (within 8, B 0) | -0.336 | -0.614 (0.010) | -0.692 [tiles -0.913]; paired -0.129 | -20.7 [tiles 4.1] | n/a [tiles 7.94] | n/a / n/a | n/a / n/a | n/a / n/a | n/a / n/a |
| Huntington (pending) | | | | | | | | | | |

Sparse survey (direction A, fraction of ceiling, LOSO + rings from labelled cells only): SEA-AD 10% 0.409, 3% 0.289, 1% 0.238; Zenodo 10% 0.494, 3% 0.392, 1% 0.351; Melanoma 10% -0.172, 3% -0.289, 1% -0.507

![summary](summary_figure.png)

## Claim verdicts

| dataset (units) | 1 contact-scale signal | 2 district-scale loss | 3 additive | 4 no transferable interaction |
|---|---|---|---|---|
| SEA-AD (27 donors) | holds | holds | holds | holds |
| Zenodo (8 donors) | holds | holds | holds | holds |
| Melanoma (11 patients) | holds | does not hold | cannot be decided (fewer than 5 units) | cannot be decided (fewer than 5 units) |
| Huntington | pending | pending | pending | pending |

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

## SIMVI melanoma TMA (CosMx, 960 genes, Zenodo 14708000), focal = macrophage

Units: patients with >= 100 macrophages (11 of 25; 26 TMA cores, patient 31790 has two). Neighbour types: the 8 coarse types of the preregistration. Status: exploratory.

Gene sets (Bruker SkinCancer_6k, committed before any fit, reference_*.csv): fine macrophage 0 rule A focal markers (69 other); the preregistered lineage retry (myeloid = Macrophage + Neutrophil + pDC + Mast; Monocyte and cDC under 100 reference cells) gives 1 focal marker (LYZ; 49 other): **the retry fails**. Direction B is macrophage, all genes only; no gene-set analyses.

1. Contact-scale signal within a sample (A): **holds**. Within fraction -0.336 over 8 valid units; placebo (100 shuffles) mean -0.614, sd 0.077, max -0.441; 0 of 100 >= real; p = 0.0099.
2. District-scale loss across samples (A): **does not hold**. Primary (LOSO scored on all focal cells of the held patient): LOSO -0.692 over 11 units (-0.129 on the 8 units that also have a within score, within -0.336; loss and recovery use these 8); loss -20.7 points (rule: >= 10); >= 10 points in 1 of 8; per-patient median -32.5 points. 5-tile scoring (as cortex): LOSO -0.913 (-0.378 on the paired units), loss 4.1 points.
Read the two A verdicts with this: the within fraction is **negative** (the model does worse than the mean composition of the held cells), so claim 1 "holds" only in the sense of the rule (above a placebo that is more negative), and the negative loss means LOSO, with about 2,900 training cells, scores above the within-sample fits (a few hundred cells or fewer); it is not evidence that the signal transfers without loss.

3. Additive to within a few percent (B, within-sample): **cannot be decided (fewer than 5 units)**. 0 valid units.
4. No transferable interaction (B, LOSO): **cannot be decided (fewer than 5 units)**. 0 valid units.

Why B has no unit: no neighbour-type pair label reaches the preregistered floor (>= 200 focal cells in >= 3 patients) among 3,101 macrophages with a labelled neighbour, so no contrast r, additive fraction, gain or null exists (raw/B_labels.csv, raw/B_pair_counts.csv). Interaction genes: not applicable (no gene set passes the stop rule).

Reported, not entering any claim: context recovery n/a primary (oracle rings 0.113 on paired units; not defined when the loss is under 3 points), 7.94 on tiles (loss under 10 points, so the ratio is unstable); sparse survey LOSO fraction, all cells: 10% -0.172, 3% -0.289, 1% -0.507 (tiles: -0.473, -0.580, -0.709); labelled cells per 100 um disc (median of section medians) 10% 23.5, 3% 6, 1% 2.

SECONDARY, T CD8 (tcd8/, in no claim): within -0.168 (4 valid units), placebo -0.535 (p 0.0099), LOSO all cells -0.985 (5 units; tiles -1.376), paired loss 32.4 points (tiles 43.7); claim rules would read "cannot be decided (fewer than 5 units)" / "cannot be decided (claim 1 does not hold or fewer than 5 units)"; direction B 0 valid units.

Caveats: per-unit cells are few (100 to 579 macrophages), per-repeat scores on 20 percent tiles are noisy (A_per_unit.csv); units whose training folds are not larger than the committed validation draw have no within score.

## Caveats on the cortex verdicts (verdicts unchanged)
- SEA-AD claim 2: the mean loss of 10.4 points passes the 10-point rule, but the median per-donor loss is 0.1 points, and without donor H21.33.028 the mean loss is 3.6 points (post hoc).
- Zenodo claim 3: depends on how the null r criterion is read; |mean r| over donors = 0.014 (adopted reading) passes < 0.02, mean |r| = 0.0205 does not (claim 3 would then be "cannot be decided").
- Context recovery above 1 (SEA-AD 4.91, Zenodo 2.97) means LOSO with oracle context scores above the within-sample expression-only model.

Files: per-dataset README.md, A_*.csv (direction A), B_*.csv (direction B), interaction_*.csv; DEVIATIONS.md and issues.md in this folder.

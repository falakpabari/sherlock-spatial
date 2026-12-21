# Breadth suite: results for the datasets run so far (SEA-AD MTG, Zenodo 16703438, SIMVI melanoma, CosMx NSCLC; NSCLC myeloid second reading, post hoc; GBM, not independent)

Preregistration: docs/PREREGISTRATION_BREADTH.md (commit 93b2748 when the runs started; later commits ccfe697 and 351ebab amend NSCLC, melanoma and Huntington only and change no cortex rule). Gene-set files: results/gene_sets_reference.csv (last commit 39727c0, sha256 cf7f7b24...), results/gene_sets_confirmatory_zenodo16703438.csv (last commit 16c2bc3, sha256 c64605a2...). Status: exploratory (see the preregistration). Per tissue, claims are never pooled. Melanoma was run later (gene-set commit bb6ff35, before any melanoma fit). NSCLC (He 2022) was run last, on the VM (focal type and gene sets committed before any NSCLC fit). Huntington (pending) is not run here. The NSCLC myeloid second reading was declared POST HOC, after the registered NSCLC results were seen (preregistration amendment, fourth entry, commit 7609d22; focal labels committed in c5f5ab9 before any myeloid fit).

## Cortex verdicts (SEA-AD MTG and Zenodo 16703438)

Registered rules; both datasets are sufficient under the second reading and claim 1 also holds under it. Details and caveats follow the table.

| dataset (units) | 1 contact-scale signal (within vs placebo, p) | 2 district-scale loss (LOSO, loss) | 3 additive (within gain after squares; shuffled / permuted null) | 4 no transferable interaction (LOSO gain; shuffled / permuted null; net) |
|---|---|---|---|---|
| SEA-AD (27 donors) | **holds**: 0.301 vs -0.040, p 0.0099 | **holds**: LOSO 0.197, loss 10.4 points | **holds**: -0.0025; -0.0002 / -0.0032 | **holds**: +0.0141; +0.0041 / -0.0002; net +0.0100 |
| Zenodo (8 donors) | **holds**: 0.447 vs -0.039, p 0.0099 | **holds**: LOSO 0.318, loss 12.9 points | **holds**: -0.0045; -0.0001 / -0.0031 | **holds**: +0.0036; +0.0001 / +0.0038; net +0.0034 |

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

## Caveats on the cortex verdicts (verdicts unchanged)
- SEA-AD claim 2: the mean loss of 10.4 points passes the 10-point rule, but the median per-donor loss is 0.1 points, and without donor H21.33.028 the mean loss is 3.6 points (post hoc).
- Zenodo claim 3: depends on how the null r criterion is read; |mean r| over donors = 0.014 (adopted reading) passes < 0.02, mean |r| = 0.0205 does not (claim 3 would then be "cannot be decided").
- Context recovery above 1 (SEA-AD 4.91, Zenodo 2.97) means LOSO with oracle context scores above the within-sample expression-only model.

## Summary table (registered readings and second readings)

Fractions of ceiling: direction A = R2 over the Spearman-Brown reliability (4480 pipeline, DM head); direction B = contrast r over its square root (4762 suite, ridge alpha 1.0, lowfrac), additive fraction = score(a) / score(c); w = within-sample, L = leave-one-sample-out. Unit = donor (melanoma, NSCLC: patient). LOSO scoring: SEA-AD and Zenodo are scored on the 5 held block tiles of the held-out unit; melanoma and NSCLC on all focal cells of the held-out unit (the preregistration text, primary) with the 5-tile value in brackets (DEVIATIONS.md). Melanoma direction B has no unit with a valid score (no neighbour label reaches the preregistered cell floor), so its columns are n/a; NSCLC direction B has fewer than 5 units with a score, so its direction B numbers enter no claim. The row NSCLC myeloid (post hoc) is a SECOND READING declared after the registered NSCLC (plasmablast) results were seen (preregistration amendment, fourth entry): focal = the six myeloid labels, same scripts and rules; it never replaces the registered NSCLC row. The row GBM (not independent) is the 4480 glioblastoma data (4 patients, one Xenium section each; focal = authors' major label myeloid or microglia; 11 neighbour types; 100 um cap), analysed before the preregistration, so it is not an independent test; scored with the same scripts and rules (LOSO on all focal cells, tiles in brackets); with 4 units every registered claim is 'cannot be decided (fewer than 5 units)' and the second reading is insufficient by construction; its numbers are for the record. The last two columns hold the second readings, added after the cortex and melanoma results were seen (preregistration amendment, third entry); INSUFFICIENT = fewer than 5 units with both a positive ceiling and at least 500 focal cells (direction A), registered numbers kept. Huntington is pending. Zenodo's confirmatory PASS (docs/PREREGISTRATION_CONFIRMATORY.md) is a record under its own rule (no permuted-expression null); the breadth rule scores both nulls.

| dataset | units | within | placebo (p) | across (LOSO) | loss (points) | context recovery | additive fraction w / L | gain after squares w / L | shuffled null w / L | permuted null w / L | units with ceiling > 0 and >= 500 focal cells (second reading) | claim 1 registered / second (within also > 0) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| SEA-AD | 27 | 0.301 | -0.040 (0.010) | 0.197 | 10.4 | 4.91 | 0.987 / 0.963 | -0.0025 / +0.0141 | -0.0002 / +0.0041 | -0.0032 / -0.0002 | 27 of 27 | holds / holds |
| Zenodo | 8 | 0.447 | -0.039 (0.010) | 0.318 | 12.9 | 2.97 | 0.977 / 0.966 | -0.0045 / +0.0036 | -0.0001 / +0.0001 | -0.0031 / +0.0038 | 8 of 8 | holds / holds |
| Melanoma | 11 (within 8, B 0) | -0.336 | -0.614 (0.010) | -0.692 [tiles -0.913]; paired -0.129 | -20.7 [tiles 4.1] | n/a [tiles 7.94] | n/a / n/a | n/a / n/a | n/a / n/a | n/a / n/a | 1 of 25: INSUFFICIENT | holds / does not hold |
| NSCLC | 5 (within 5, B 2) | -0.061 | -0.141 (0.010) | -0.453 [tiles -0.566]; paired -0.453 | 39.2 [tiles 50.4] | 1.31 [tiles 1.14] | 1.008 / 0.943 | -0.0067 / +0.0045 | +0.0010 / +0.0142 | +0.0017 / +0.0075 | 4 of 5: INSUFFICIENT | holds / does not hold |
| NSCLC myeloid (post hoc) | 5 (within 5, B 5) | 0.374 | -0.026 (0.010) | 0.017 [tiles -0.067]; paired 0.017 | 35.7 [tiles 44.1] | 1.38 [tiles 1.21] | 0.989 / 0.981 | +0.0029 / -0.0086 | -0.0000 / +0.0077 | +0.0049 / -0.0046 | 5 of 5 | holds / holds |
| GBM (not independent) | 4 (within 4, B 4) | 0.789 | -0.018 (0.010) | 0.431 [tiles 0.401]; paired 0.431 | 35.8 [tiles 38.8] | 0.77 [tiles 0.73] | 0.974 / 0.982 | +0.0067 / -0.0027 | +0.0000 / +0.0052 | +0.0045 / -0.0030 | 4 of 4: INSUFFICIENT | cannot be decided / cannot be decided |
| Huntington (pending) | | | | | | | | | | | | |

Sparse survey (direction A, fraction of ceiling, LOSO + rings from labelled cells only): SEA-AD 10% 0.409, 3% 0.289, 1% 0.238; Zenodo 10% 0.494, 3% 0.392, 1% 0.351; Melanoma 10% -0.172, 3% -0.289, 1% -0.507; NSCLC 10% -0.062, 3% -0.206, 1% -0.339; NSCLC myeloid (post hoc) 10% 0.419, 3% 0.315, 1% 0.191; GBM (not independent) 10% 0.606, 3% 0.520, 1% 0.463

![summary](summary_figure.png)

## Claim verdicts

Claims 1 to 4 are the registered readings. 'Claim 1, second' and the sample count are SECOND READINGS added after the cortex and melanoma results were seen (preregistration amendment, third entry; no NSCLC score had been read). A dataset that is insufficient under the second reading has its registered verdicts in the appendix. The NSCLC myeloid row is itself a post hoc second reading (fourth entry); its claim rules are the registered ones.

| dataset (units) | units with ceiling > 0 and >= 500 focal cells | 1 contact-scale signal | claim 1, second (within also > 0) | 2 district-scale loss | 3 additive | 4 no transferable interaction |
|---|---|---|---|---|---|---|
| SEA-AD (27 donors) | 27 of 27 | holds | holds | holds | holds | holds |
| Zenodo (8 donors) | 8 of 8 | holds | holds | holds | holds | holds |
| Melanoma (11 patients) | 1 of 25 | insufficient (direction A; appendix) | insufficient | insufficient (appendix) | cannot be decided (fewer than 5 units) | cannot be decided (fewer than 5 units) |
| NSCLC (5 patients) | 4 of 5 | insufficient (direction A; appendix) | insufficient | insufficient (appendix) | cannot be decided (fewer than 5 units) | cannot be decided (fewer than 5 units) |
| NSCLC myeloid (post hoc) (5 patients) | 5 of 5 | holds | holds | holds | holds | holds |
| GBM (not independent) (4 patients) | 4 of 4 | insufficient (direction A; appendix) | insufficient | insufficient (appendix) | cannot be decided (fewer than 5 units) | cannot be decided (fewer than 5 units) |
| Huntington | pending | pending | pending | pending | pending | pending |

Per-unit focal cells (and ceiling) behind the count, for the insufficient datasets and NSCLC (all units of every dataset: second_readings_samples.csv):

- Melanoma: 31767 579 (ceiling 0.32), 31793 310 (ceiling 0.34), 31816 308 (ceiling 0.36), 31797 267 (ceiling 0.38), 31788 227 (ceiling 0.31), 31815 210 (ceiling 0.43), 31770 199 (ceiling 0.46), 31796 131 (ceiling 0.46), 31790 122 (ceiling -0.04), 31786 102 (ceiling 0.15), 31787 100 (ceiling 0.39), 31792 90, 31795 86, 31791 67, 31810 51, 31769 50, 29873 47, 31817 38, 31812 25, 20477 21, 31808 20, 31794 20, 31811 17, 31814 10, 28824 4
- NSCLC: Lung5 22,798 (ceiling 0.37), Lung9 8,683 (ceiling 0.33), Lung12 5,045 (ceiling 0.40), Lung13 1,638 (ceiling 0.29), Lung6 411 (ceiling 0.26)
- GBM (not independent): SNU25 44,635 (ceiling 0.30), SNU21 34,420 (ceiling 0.42), SNU18 23,539 (ceiling 0.41), SNU33 20,419 (ceiling 0.60)

## CosMx NSCLC (He 2022), focal = myeloid lineage: SECOND READING, POST HOC

Declared after the registered NSCLC (plasmablast) results were seen (preregistration amendment, fourth entry, commit 7609d22). It does not replace the registered NSCLC verdicts (appendix). Prior reason: the 4480 external NSCLC result with a myeloid focal type, niche-project results/ring_js_dataset_summary.csv (row nsclc): within-slide DM 0.333 of ceiling, LOPO DM -0.188, loss 52.1 points (focal there: macrophage, monocyte, mDC, pDC).

Focal labels (Giotto `cell_type`, as the registered run): macrophage, monocyte, mDC, pDC, neutrophil, mast; 170,561 focal cells: Lung12 20,397, Lung13 23,021, Lung5 88,532, Lung6 9,290, Lung9 29,321. Units: 5 patients (8 slides; all slides of a patient held out together). Neighbour types: the 9 coarse types (direction A); direction B drops the myeloid, neutrophil and mast columns (all of their cells are focal). Same scripts, rules and seeds as the registered run. Direction B: all genes only; interaction genes not applicable (no gene sets).

Second readings: 5 of 5 units have a positive ceiling and >= 500 focal cells (sufficient); ceilings Lung12 0.45, Lung13 0.54, Lung5 0.48, Lung6 0.59, Lung9 0.50. Claim 1, second reading (within also > 0): **holds**.

1. Contact-scale signal within a sample (A): **holds**. Within fraction 0.374 (5 units; per patient Lung12 +0.210, Lung13 +0.484, Lung5 +0.441, Lung6 +0.461, Lung9 +0.273); placebo (100 shuffles) mean -0.026, sd 0.002, max -0.022; 0 of 100 >= real; p = 0.0099.
2. District-scale loss across samples (A): **holds**. LOSO 0.017 on all focal cells of the held patient (per patient Lung12 -0.143, Lung13 -0.191, Lung5 +0.133, Lung6 +0.110, Lung9 +0.175); loss 35.7 points (rule: >= 10); >= 10 points in 4 of 5; per-patient median 35.1 points. 5-tile scoring: LOSO -0.067, loss 44.1 points.
3. Additive to within a few percent (B, within-sample): **holds**. 5 units. Fractions a / b / c = 0.735 / 0.740 / 0.743 (additive fraction 0.989); gain after squares +0.0029 (positive in 4 of 5); shuffled-columns null -0.0000 (passes: False); permuted-expression null +0.0049 (gain minus null -0.0020; passes: False); net +0.0029. Null adoption: True (max |mean null r| 0.0055; mean of |r| reading 0.0123, adopted True).
4. No transferable interaction (B, LOSO): **holds**. 5 units. Fractions a / b / c = 0.394 / 0.410 / 0.401 (additive fraction 0.981); gain after squares -0.0086 (positive in 1 of 5); shuffled-columns null +0.0077 (passes: False); permuted-expression null -0.0046 (gain minus null -0.0040; passes: False); net -0.0163.

Direction B labels: 20 supported neighbour labels; focal cells with a labelled neighbour Lung12 20,389, Lung13 23,020, Lung5 88,530, Lung6 9,285, Lung9 29,309 (cosmx_nsclc/myeloid/raw/B_labels.csv).

Reported, not entering any claim: context recovery 1.38 (oracle rings 0.509; per-patient 0.77 to 4.87 over 5 patients with loss >= 3 points); tiles 1.21; sparse survey LOSO fraction, all cells: 10% 0.419, 3% 0.315, 1% 0.191 (tiles: 0.363, 0.250, 0.123); labelled cells per 100 um disc (median of section medians) 10% 15.5, 3% 5, 1% 1.

## GBM Xenium (4480 data; 4 patients), focal = myeloid + microglia: NOT INDEPENDENT (analysed before the preregistration)

GBM is the dataset in which the four-part pattern was first seen (preregistration, Purpose and Status); it is scored here with the same scripts and rules as the other rows, for the record. It is not an independent test. Inputs: the 4480 per-patient inputs rebuilt from the extracted Xenium sections with the prepare_gbm.py logic (gbm/rebuild_comparison.md; scRNA arrays copied, not rebuilt). Units: 4 patients, one section each (SNU18 = S6, SNU21 = SNU21, SNU25 = S34, SNU33 = SNU33); unit = section = patient.

Focal labels: myeloid, microglia (authors' `major`; niche-project config data.myeloid_major, the 4480 myeloid set); 123,013 focal cells: SNU18 23,539, SNU21 34,420, SNU25 44,635, SNU33 20,419. Neighbour types: the 11 `major` types (OPC, astrocyte, endothelial, fibroblast, lymphoid, microglia, myeloid, neoplastic, neurons, oligodendrocyte, pericytes); unlabelled cells are no type. Graph: Delaunay with a 100 um edge cap, as every other breadth dataset (SEA-AD choose_cap gives 100 um; Zenodo, melanoma and NSCLC fix 100 um); the 4480 GBM analyses used a 50 um cap, so the numbers here are not the 4480 numbers. Expression: ln(1 + CP10K) over the 347 genes of the 4480 gene list (direction A; log2 for direction B). Direction B: 9 non-focal neighbour columns (myeloid and microglia are all focal), all genes primary.

Registered verdicts: with 4 units (< 5) every claim is **cannot be decided (fewer than 5 units)**: claim 1 cannot be decided (fewer than 5 units); claim 2 cannot be decided (claim 1 does not hold or fewer than 5 units); claim 3 cannot be decided (fewer than 5 units); claim 4 cannot be decided (fewer than 5 units). Second readings: 4 of 4 units have a positive ceiling and >= 500 focal cells, so the dataset is **insufficient** by construction (the rule needs 5 units and GBM has 4); claim 1, second reading: **cannot be decided**. Ceilings SNU18 0.41, SNU21 0.42, SNU25 0.30, SNU33 0.60.

Numbers for the record (enter no claim):
1. Within fraction 0.789 (per patient SNU18 +0.766, SNU21 +0.856, SNU25 +0.783, SNU33 +0.751); placebo (100 shuffles) mean -0.018, sd 0.001, max -0.016; 0 of 100 >= real; p = 0.0099.
2. LOSO 0.431 on all focal cells of the held patient (per patient SNU18 +0.180, SNU21 +0.658, SNU25 +0.338, SNU33 +0.549); loss 35.8 points; >= 10 points in 4 of 4; per-patient median 32.3 points. 5-tile scoring: LOSO 0.401, loss 38.8 points.
3. Direction B within-sample: 4 units; fractions a / b / c = 0.866 / 0.882 / 0.889 (additive fraction 0.974); gain after squares +0.0067; shuffled-columns null +0.0000; permuted-expression null +0.0045; net +0.0067; passes shuffled / permuted: True / False; null adopted: True.
4. Direction B LOSO: 4 units; fractions a / b / c = 0.708 / 0.724 / 0.721 (additive fraction 0.982); gain after squares -0.0027 (positive in 0 of 4); shuffled-columns null +0.0052; permuted-expression null -0.0030; net -0.0079; passes shuffled / permuted: False / False.

Direction B labels: 19 supported neighbour labels; focal cells with a labelled neighbour SNU18 23,512, SNU21 34,401, SNU25 44,606, SNU33 20,417 (gbm/raw/B_labels.csv).

Reported, not entering any claim: context recovery 0.77 (oracle rings 0.708; per-patient 0.64 to 1.16 over 4 patients with loss >= 3 points); tiles 0.73; sparse survey LOSO fraction, all cells: 10% 0.606, 3% 0.520, 1% 0.463 (tiles: 0.577, 0.483, 0.423); labelled cells per 100 um disc (median of section medians) 10% 11.5, 3% 3.5, 1% 1.
Interaction genes (top 15 by held-out per-gene R2 gain of c over b; one-sided hypergeometric enrichment p against the base rate; descriptive; authors' 63 / 285 split primary, rules A and B from the exploratory Xenium-window reference): within authors focal 5/15 (set 63 of 347, expected 2.7) p=0.115; within authors other 10/15 (set 284 of 347, expected 12.3) p=0.963; within rule A focal 4/15 (set 31 of 347, expected 1.3) p=0.035; within rule A other 4/15 (set 165 of 347, expected 7.1) p=0.975; within rule B focal 1/15 (set 15 of 347, expected 0.6) p=0.492; within rule B other 1/15 (set 69 of 347, expected 3.0) p=0.967; LOSO authors focal 0/15 (set 63 of 347, expected 2.7) p=1.000; LOSO authors other 15/15 (set 284 of 347, expected 12.3) p=0.046; LOSO rule A focal 0/15 (set 31 of 347, expected 1.3) p=1.000; LOSO rule A other 8/15 (set 165 of 347, expected 7.1) p=0.422; LOSO rule B focal 0/15 (set 15 of 347, expected 0.6) p=1.000; LOSO rule B other 3/15 (set 69 of 347, expected 3.0) p=0.602.

Input rebuild: 63 of 63 files byte-identical to the originals (gbm/rebuild_comparison.md). G0d reproduction (niche-project sparse survey, part C, 4480 graph, 50 um cap; tolerance 0.02 per row): rebuilt inputs 71 of 80 rows within 0.02, 9 fail (max |diff| 0.066); original inputs 71 of 80 rows within 0.02, 9 fail (max |diff| 0.066); gbm/g0d_partC.md.

## Appendix: registered verdicts of melanoma and NSCLC (plasmablast)

These are the preregistered readings, unchanged. Both datasets are insufficient for direction A under the second reading (summary table).

| dataset (units) | units with ceiling > 0 and >= 500 focal cells | 1 contact-scale signal | claim 1, second (within also > 0) | 2 district-scale loss | 3 additive | 4 no transferable interaction |
|---|---|---|---|---|---|---|
| Melanoma (11 patients) | 1 of 25 | holds | does not hold | does not hold | cannot be decided (fewer than 5 units) | cannot be decided (fewer than 5 units) |
| NSCLC (5 patients) | 4 of 5 | holds | does not hold | holds | cannot be decided (fewer than 5 units) | cannot be decided (fewer than 5 units) |

## CosMx NSCLC (He 2022; 8 slides, 5 patients, 960 genes), focal = plasmablast

Units: 5 patients (all slides of a patient held out together; section = slide), 38,575 focal plasmablasts. Neighbour types: the 9 coarse types of the niche-project NSCLC loader. Coordinates: pixels x 0.18 um (He et al. methods, 180 nm/pixel). Status: exploratory.

Focal type, by the preregistered rule (../breadth/nsclc_focal_rule.csv): Plasmablast and Endothelial have 1 rule A focal marker each, every other candidate 0; the tie goes to more focal cells (38,575 against 38,326). 804 of the 960 panel genes are in the reference. Gene sets (Bruker LungCancer_6k, committed before any fit, cosmx_nsclc/reference_*.csv): fine type 1 rule A focal marker (79 other); the preregistered lineage retry (lymphoid) gives 2 focal markers (19 other): **the retry fails**. Direction B is plasmablast, all genes only; no gene-set or interaction-gene enrichment analysis. The marker rule barely separates the focal type from the rest on this panel, so the focal choice rests on one gene.

1. Contact-scale signal within a sample (A): **holds**. Within fraction -0.061 (5 units); placebo (100 shuffles) mean -0.141, sd 0.015, max -0.106; 0 of 100 >= real; p = 0.0099. Second reading (within also > 0): **does not hold**.
Plainly: the within-sample fraction is **negative**, so claim 1 "holds" only because the placebo is worse; it is not evidence of signal. Per patient the within fraction is positive in 2 of 5 (Lung12 +0.109, Lung13 -0.017, Lung5 +0.075, Lung6 -0.467, Lung9 -0.005).
2. District-scale loss across samples (A): **holds**. LOSO -0.453 (all focal cells of the held patient); loss 39.2 points (rule: >= 10); >= 10 points in 4 of 5; per-patient median 32.1 points. 5-tile scoring: LOSO -0.566, loss 50.4 points. Plainly: there is no positive within-sample score to lose, so the verdict says that prediction is much worse on a new patient (below the held-cell mean in both settings), not that a real signal is lost.
3. Additive to within a few percent (B, within-sample): **cannot be decided (fewer than 5 units)**. 2 units with a score (Lung5, Lung9). Shown for the record only: fractions a / b / c = 0.548 / 0.551 / 0.544; gain after squares -0.0067; shuffled-columns null +0.0010; permuted-expression null +0.0017.
4. No transferable interaction (B, LOSO): **cannot be decided (fewer than 5 units)**. 2 units. For the record: a / b / c = 0.538 / 0.566 / 0.571; gain +0.0045; shuffled null +0.0142; permuted null +0.0075.

Why B has 2 units: three neighbour labels are supported (T/NK+fibroblast, T/NK+myeloid, fibroblast+myeloid); a patient needs all three with >= 200 focal cells, which only Lung5 and Lung9 have (cosmx_nsclc/raw/B_labels.csv).

Reported, not entering any claim: context recovery 1.31 (oracle rings 0.061; per-patient 0.90 to 2.79); sparse survey LOSO fraction, all cells: 10% -0.062, 3% -0.206, 1% -0.339 (tiles: -0.136, -0.286, -0.415); labelled cells per 100 um disc (median of section medians) 10% 18, 3% 5.5, 1% 2.

## SIMVI melanoma TMA (CosMx, 960 genes, Zenodo 14708000), focal = macrophage

Units: patients with >= 100 macrophages (11 of 25; 26 TMA cores, patient 31790 has two). Neighbour types: the 8 coarse types of the preregistration. Status: exploratory.

Gene sets (Bruker SkinCancer_6k, committed before any fit, reference_*.csv): fine macrophage 0 rule A focal markers (69 other); the preregistered lineage retry (myeloid = Macrophage + Neutrophil + pDC + Mast; Monocyte and cDC under 100 reference cells) gives 1 focal marker (LYZ; 49 other): **the retry fails**. Direction B is macrophage, all genes only; no gene-set analyses.

1. Contact-scale signal within a sample (A): **holds**. Within fraction -0.336 over 8 valid units; placebo (100 shuffles) mean -0.614, sd 0.077, max -0.441; 0 of 100 >= real; p = 0.0099.
2. District-scale loss across samples (A): **does not hold**. Primary (LOSO scored on all focal cells of the held patient): LOSO -0.692 over 11 units (-0.129 on the 8 units that also have a within score, within -0.336; loss and recovery use these 8); loss -20.7 points (rule: >= 10); >= 10 points in 1 of 8; per-patient median -32.5 points. 5-tile scoring (as cortex): LOSO -0.913 (-0.378 on the paired units), loss 4.1 points.
Read the two A verdicts with this: the within fraction is **negative** (the model does worse than the mean composition of the held cells), so claim 1 "holds" only in the sense of the rule (above a placebo that is more negative), and the negative loss means LOSO, with about 2,900 training cells, scores above the within-sample fits (a few hundred cells or fewer); it is not evidence that the signal transfers without loss.
Plainly: the within-sample fraction is negative, so claim 1 "holds" only because the placebo is worse; it is not evidence of signal.

3. Additive to within a few percent (B, within-sample): **cannot be decided (fewer than 5 units)**. 0 valid units.
4. No transferable interaction (B, LOSO): **cannot be decided (fewer than 5 units)**. 0 valid units.

Why B has no unit: no neighbour-type pair label reaches the preregistered floor (>= 200 focal cells in >= 3 patients) among 3,101 macrophages with a labelled neighbour, so no contrast r, additive fraction, gain or null exists (raw/B_labels.csv, raw/B_pair_counts.csv). Interaction genes: not applicable (no gene set passes the stop rule).

Reported, not entering any claim: context recovery n/a primary (oracle rings 0.113 on paired units; not defined when the loss is under 3 points), 7.94 on tiles (loss under 10 points, so the ratio is unstable); sparse survey LOSO fraction, all cells: 10% -0.172, 3% -0.289, 1% -0.507 (tiles: -0.473, -0.580, -0.709); labelled cells per 100 um disc (median of section medians) 10% 23.5, 3% 6, 1% 2.

SECONDARY, T CD8 (tcd8/, in no claim): within -0.168 (4 valid units), placebo -0.535 (p 0.0099), LOSO all cells -0.985 (5 units; tiles -1.376), paired loss 32.4 points (tiles 43.7); claim rules would read "cannot be decided (fewer than 5 units)" / "cannot be decided (claim 1 does not hold or fewer than 5 units)"; direction B 0 valid units.

Caveats: per-unit cells are few (100 to 579 macrophages), per-repeat scores on 20 percent tiles are noisy (A_per_unit.csv); units whose training folds are not larger than the committed validation draw have no within score.

Files: per-dataset README.md, A_*.csv (direction A), B_*.csv (direction B), interaction_*.csv; DEVIATIONS.md and issues.md in this folder.

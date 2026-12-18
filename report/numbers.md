# Numbers the report will cite

Every value read by script from the committed files. Filters unless stated: control=lowfrac, alpha=1.0, metric=frac_contrast (score = contrast r / contrast ceiling). Fraction rows use pair=gain_pairs_after_squares (columns score_a_mean = additive, score_lo_mean = +squares, score_hi_mean = +squares+pairs).

## F1 spillover split (gene sets)
- 348 panel genes = 63 myeloid-state + 285 other (assert in scripts/15_f_items.py; lists results/spatial_input/myeloid_state_63_genes.csv, spillover_full_285_genes.csv)
- gene set 348: gene_set=all348
- gene set 63: gene_set=my63
- gene set 285: gene_set=non285

## Fraction of ceiling, additive / +squares / +squares+pairs
- set=348, scope=SNU21 within: additive 0.9060, +squares 0.9280, +squares+pairs 0.9334 (results/final/f_items_summary.csv :: gene_set=all348, setting=within, patient=SNU21, pair=gain_pairs_after_squares, columns score_a_mean / score_lo_mean / score_hi_mean)
- set=63, scope=SNU21 within: additive 0.8386, +squares 0.8649, +squares+pairs 0.8698 (results/final/f_items_summary.csv :: gene_set=my63, setting=within, patient=SNU21, pair=gain_pairs_after_squares, columns score_a_mean / score_lo_mean / score_hi_mean)
- set=285, scope=SNU21 within: additive 0.9170, +squares 0.9382, +squares+pairs 0.9439 (results/final/f_items_summary.csv :: gene_set=non285, setting=within, patient=SNU21, pair=gain_pairs_after_squares, columns score_a_mean / score_lo_mean / score_hi_mean)
- set=348, scope=LOPO (mean of 4 held-out patients): additive 0.7032, +squares 0.7347, +squares+pairs 0.7287 (results/final/f_items_summary.csv :: gene_set=all348, setting=lopo, patient=all_heldout, pair=gain_pairs_after_squares, columns score_a_mean / score_lo_mean / score_hi_mean)
- set=63, scope=LOPO (mean of 4 held-out patients): additive 0.5345, +squares 0.5812, +squares+pairs 0.5652 (results/final/f_items_summary.csv :: gene_set=my63, setting=lopo, patient=all_heldout, pair=gain_pairs_after_squares, columns score_a_mean / score_lo_mean / score_hi_mean)
- set=285, scope=LOPO (mean of 4 held-out patients): additive 0.7370, +squares 0.7659, +squares+pairs 0.7621 (results/final/f_items_summary.csv :: gene_set=non285, setting=lopo, patient=all_heldout, pair=gain_pairs_after_squares, columns score_a_mean / score_lo_mean / score_hi_mean)

## Within-patient additive fraction of ceiling, 63 genes, other patients
- SNU18: additive 0.9247, +squares 0.9471, +squares+pairs 0.9635 (results/final/f_items_summary.csv :: gene_set=my63, setting=within, patient=SNU18, pair=gain_pairs_after_squares)
- SNU21: additive 0.8386, +squares 0.8649, +squares+pairs 0.8698 (results/final/f_items_summary.csv :: gene_set=my63, setting=within, patient=SNU21, pair=gain_pairs_after_squares)
- SNU25: additive 0.9764, +squares 1.0100, +squares+pairs 1.0312 (results/final/f_items_summary.csv :: gene_set=my63, setting=within, patient=SNU25, pair=gain_pairs_after_squares)
- SNU33: additive 0.7738, +squares 0.7955, +squares+pairs 0.8166 (results/final/f_items_summary.csv :: gene_set=my63, setting=within, patient=SNU33, pair=gain_pairs_after_squares)

## Contrast r and ceilings (additive design, mean over folds x seeds; within = 5 folds x 3 seeds, LOPO = one fit per held-out patient)
(source results/final/f_items.csv, design=a_additive, control=lowfrac, alpha=1.0, columns r_contrast, r_pooled, ceiling_contrast, ceiling_pooled)
- within SNU21, set=348: r_contrast 0.8207, r_pooled 0.8057, ceiling_contrast 0.9067, ceiling_pooled 0.9133 (n rows 15)
- within SNU21, set=63: r_contrast 0.7034, r_pooled 0.6900, ceiling_contrast 0.8415, ceiling_pooled 0.8616 (n rows 15)
- within SNU21, set=285: r_contrast 0.8404, r_pooled 0.8251, ceiling_contrast 0.9171, ceiling_pooled 0.9204 (n rows 15)
- lopo SNU18, set=348: r_contrast 0.6186, r_pooled 0.6458, ceiling_contrast 0.9606, ceiling_pooled 0.9629 (n rows 1)
- lopo SNU18, set=63: r_contrast 0.4573, r_pooled 0.5267, ceiling_contrast 0.9538, ceiling_pooled 0.9554 (n rows 1)
- lopo SNU18, set=285: r_contrast 0.6618, r_pooled 0.6596, ceiling_contrast 0.9628, ceiling_pooled 0.9633 (n rows 1)
- lopo SNU21, set=348: r_contrast 0.7185, r_pooled 0.6207, ceiling_contrast 0.9764, ceiling_pooled 0.9788 (n rows 1)
- lopo SNU21, set=63: r_contrast 0.5306, r_pooled 0.4216, ceiling_contrast 0.9572, ceiling_pooled 0.9645 (n rows 1)
- lopo SNU21, set=285: r_contrast 0.7521, r_pooled 0.6502, ceiling_contrast 0.9795, ceiling_pooled 0.9809 (n rows 1)
- lopo SNU25, set=348: r_contrast 0.7495, r_pooled 0.7078, ceiling_contrast 0.9727, ceiling_pooled 0.9793 (n rows 1)
- lopo SNU25, set=63: r_contrast 0.6461, r_pooled 0.6191, ceiling_contrast 0.9499, ceiling_pooled 0.9591 (n rows 1)
- lopo SNU25, set=285: r_contrast 0.7695, r_pooled 0.7297, ceiling_contrast 0.9768, ceiling_pooled 0.9826 (n rows 1)
- lopo SNU33, set=348: r_contrast 0.6499, r_pooled 0.6294, ceiling_contrast 0.9814, ceiling_pooled 0.9790 (n rows 1)
- lopo SNU33, set=63: r_contrast 0.4094, r_pooled 0.4287, ceiling_contrast 0.9659, ceiling_pooled 0.9632 (n rows 1)
- lopo SNU33, set=285: r_contrast 0.6943, r_pooled 0.6661, ceiling_contrast 0.9844, ceiling_pooled 0.9822 (n rows 1)
- within, all four patients, 63 genes: mean additive r_contrast 0.748, r_pooled 0.686, ceiling_contrast 0.853, ceiling_pooled 0.867 (matches results/final/f_items_notes.md F2)

## Sanity anchor (SNU21 fold 0, seed 0, 348 genes, lowfrac, additive, alpha 1.0; results/final/f_items.csv)
- pooled r 0.78964 (column r_pooled), pooled ceiling 0.91558 (column ceiling_pooled); also in results/final/f_decision.txt SANITY line

## Gain after squares (c minus b), mean +/- sd over folds, positive folds, paired t, p; 63 genes, within patient
(results/final/f_items_summary.csv :: pair=gain_pairs_after_squares, setting=within, gene_set=my63; columns gain_mean, gain_sd, positive_folds, n_folds, paired_t, p)
- SNU21: +0.0049 +/- 0.0019, 5 of 5 folds positive, t 5.85, p 0.00425
- SNU18: +0.0164 +/- 0.0021, 5 of 5 folds positive, t 17.56, p 6.17e-05
- SNU25: +0.0212 +/- 0.0026, 5 of 5 folds positive, t 18.35, p 5.19e-05
- SNU33: +0.0211 +/- 0.0060, 5 of 5 folds positive, t 7.91, p 0.00138

## Gain after squares, other gene sets, SNU21 within (same file and columns)
- set=348: +0.0054 +/- 0.0017, 5 of 5 positive, t 7.30, p 0.00187
- set=63: +0.0049 +/- 0.0019, 5 of 5 positive, t 5.85, p 0.00425
- set=285: +0.0056 +/- 0.0015, 5 of 5 positive, t 8.39, p 0.00111

## F3 saturation control: gain of squares over additive, and pairs over additive (63 genes; same file, pair=gain_squares / gain_pairs_vs_additive)
- gain_squares, within SNU21: +0.0263 +/- 0.0144, 5 of 5 positive, t 4.07, p 0.0152
- gain_squares, within SNU18: +0.0224 +/- 0.0039, 5 of 5 positive, t 12.75, p 0.000218
- gain_squares, within SNU25: +0.0337 +/- 0.0118, 5 of 5 positive, t 6.38, p 0.0031
- gain_squares, within SNU33: +0.0217 +/- 0.0025, 5 of 5 positive, t 19.55, p 4.04e-05
- gain_squares, LOPO all_heldout: +0.0467 +/- 0.0335, 4 of 4 positive
- gain_pairs_vs_additive, within SNU21: +0.0312 +/- 0.0141, 5 of 5 positive, t 4.94, p 0.00779
- gain_pairs_vs_additive, within SNU18: +0.0388 +/- 0.0027, 5 of 5 positive, t 32.66, p 5.24e-06
- gain_pairs_vs_additive, within SNU25: +0.0549 +/- 0.0103, 5 of 5 positive, t 11.94, p 0.000282
- gain_pairs_vs_additive, within SNU33: +0.0428 +/- 0.0042, 5 of 5 positive, t 23.01, p 2.11e-05
- gain_pairs_vs_additive, LOPO all_heldout: +0.0307 +/- 0.0361, 3 of 4 positive

## F5 leave-one-patient-out, gain after squares, 63 genes (same file, setting=lopo, pair=gain_pairs_after_squares, column gain_mean)
- SNU18: -0.0318 (positive folds 0 of 1)
- SNU21: -0.0087 (positive folds 0 of 1)
- SNU25: -0.0230 (positive folds 0 of 1)
- SNU33: -0.0005 (positive folds 0 of 1)
- all_heldout (mean of 4): -0.0160 +/- 0.0141, 0 of 4 held-out patients positive

## F2 pooled-score comparison (the pooled gain after squares, 63 genes, SNU21)
- pooled gain after squares: -0.0030 +/- 0.0096, 2 of 5 positive (results/final/f_items_summary.csv :: metric=frac_pooled, ...)

## F6 decision rule and outcome (results/final/f_decision.txt)
- Criterion 1 (all 5 folds positive on SNU21): met. Criterion 2 (at least 3 of 4 held-out patients positive): not met.
- DECISION: the interaction term does not survive.
- Rule: gain after squares (c minus b), 63 genes, lowfrac, ridge alpha 1.0, positive in all 5 folds within SNU21 AND positive in at least 3 of 4 held-out patients in LOPO

## November set-composition disclosure
(results/next_steps/table_paired_comparisons.csv, columns mean_diff, sd_diff, folds_sherlock_higher, n_folds; rows with sherlock=retune_set)
- vs linear on neighbor fractions: -0.1185 +/- 0.0498, SHERLOCK higher in 0 of 5 folds
- vs linear on subtype + neighbor fractions: -0.1467 +/- 0.0618, SHERLOCK higher in 0 of 5 folds
- vs cell-type (myeloid subtype) only: +0.1756 +/- 0.1912, SHERLOCK higher in 4 of 5 folds
- vs retune (pair labels): +0.0037 +/- 0.0157, SHERLOCK higher in 2 of 5 folds
- vs retune: train-minus-test gap: -0.0184 +/- 0.0148, SHERLOCK higher in 0 of 5 folds
- as stored in results/final/f_items_summary.csv (setting=november_sherlock_run_before_decision): +0.0037 +/- 0.0157, higher in 2 of 5 folds

## Interim-report headline numbers copied into Introduction / Methods
Source: /Users/falakpabari/Desktop/COMS4762/interim_report_source/interim_report.tex (outside repo; source of truth). Each string below was checked to be present in report/sections/*.tex.

- 729,307 annotated cells (Intro)
- 348-gene panel
- four patients
- seven Xenium sections
- 63 myeloid-state genes / 285 other
- 163,469 cells
- SNU25 85,287
- SNU21 34,321
- SNU18 23,454
- SNU33 20,407
- 10,000 per cell, log2, pseudocount 1
- Delaunay, 50 micron cap
- mean degree 5.8 (NOTE: INTERIM_REPORT.md says 5.7; not checkable in repo)
- under 1% isolated
- 56% neighbors non-myeloid
- oligodendrocytes 0.18
- neoplastic 0.13
- OPCs 0.01
- presence threshold 0.1
- 14 of 36 pairs (>=200 cells in >=3 patients) at 0.1; 6 at 0.2; 1 at 0.3
- control: lowest 10%, strata <20 cells skipped
- 12 to 28% overlap lowfrac/avgcomp
- patient-wide flag NE 27%, IFN 19%, BS 17%
- CellChatDB 3,233 interactions, 34 cognate pairs, 23 ligands, 25 receptors
- 19 pairs at 10%, 28 at 5%
- PC1 8.9%, PC2 6.9%
- 5x5 tile grid, 20% held out, 5 folds
- >=30 held-out cells per label, 16 to 20 labels per fold
- ceiling 0.84 to 0.94 across folds
- nine neighbor fractions, 36 pairwise products, ridge alpha 1
- Norman example 60 of 500 epochs
- v1: 300 epochs, L0 0.1
- retune: 15% validation, L0 0.5, penalties 1e-2, KL 2
- dose clipped 0 to 2
- three seeds

## Values used in Results and Discussion (generated by report/make_report_values.py from the committed CSVs)
- additive fraction of ceiling, all348, within SNU21: 0.906 (results/final/f_items_summary.csv :: score_a_mean)
- additive fraction of ceiling, all348, within SNU18: 0.947 (results/final/f_items_summary.csv :: score_a_mean)
- additive fraction of ceiling, all348, within SNU25: 0.977 (results/final/f_items_summary.csv :: score_a_mean)
- additive fraction of ceiling, all348, within SNU33: 0.895 (results/final/f_items_summary.csv :: score_a_mean)
- additive fraction of ceiling, all348, leave-one-patient-out mean of 4: 0.703 (results/final/f_items_summary.csv :: score_a_mean)
- additive fraction of ceiling, my63, within SNU21: 0.839 (results/final/f_items_summary.csv :: score_a_mean)
- additive fraction of ceiling, my63, within SNU18: 0.925 (results/final/f_items_summary.csv :: score_a_mean)
- additive fraction of ceiling, my63, within SNU25: 0.976 (results/final/f_items_summary.csv :: score_a_mean)
- additive fraction of ceiling, my63, within SNU33: 0.774 (results/final/f_items_summary.csv :: score_a_mean)
- additive fraction of ceiling, my63, leave-one-patient-out mean of 4: 0.534 (results/final/f_items_summary.csv :: score_a_mean)
- additive fraction of ceiling, non285, within SNU21: 0.917 (results/final/f_items_summary.csv :: score_a_mean)
- additive fraction of ceiling, non285, within SNU18: 0.955 (results/final/f_items_summary.csv :: score_a_mean)
- additive fraction of ceiling, non285, within SNU25: 0.977 (results/final/f_items_summary.csv :: score_a_mean)
- additive fraction of ceiling, non285, within SNU33: 0.918 (results/final/f_items_summary.csv :: score_a_mean)
- additive fraction of ceiling, non285, leave-one-patient-out mean of 4: 0.737 (results/final/f_items_summary.csv :: score_a_mean)
- gain after squares, 63 genes, within patient, range over the four patients: 0.005 to 0.021; positive folds [5] of [5] (results/final/f_items_summary.csv)
- gain after squares, SNU21, 63 genes: 0.005, sd 0.002, paired t 5.85, p 0.004 (results/final/f_items_summary.csv)
- pooled-r gain after squares, SNU21, 63 genes: -0.003, 2 of 5 folds (results/final/f_items_summary.csv :: metric=frac_pooled)
- gain after squares at ridge alpha 0.1, SNU21, 63 genes: 0.001, 2 of 5 folds (results/final/f_items_summary.csv :: alpha=0.1)
- gain after squares, 63 genes, leave-one-patient-out: mean -0.016, per patient -0.032 to -0.000, positive in 0 of 4 (results/final/f_items_summary.csv)
- gain of squares over additive, 63 genes, leave-one-patient-out: positive in 4 of 4 patients (results/final/f_items_summary.csv :: pair=gain_squares)
- gain of squares over additive, 63 genes, within patient: positive folds [5] of [5] in 4 patients; SNU21 0.026 (results/final/f_items_summary.csv :: pair=gain_squares)
- table row 63 genes, within SNU21: additive 0.839, squares 0.865, pairs 0.870, gain after squares 0.005 (results/final/f_items_summary.csv :: score_a_mean, score_lo_mean, score_hi_mean, gain_mean)
- table row 63 genes, within SNU18: additive 0.925, squares 0.947, pairs 0.963, gain after squares 0.016 (results/final/f_items_summary.csv :: score_a_mean, score_lo_mean, score_hi_mean, gain_mean)
- table row 63 genes, within SNU25: additive 0.976, squares 1.010, pairs 1.031, gain after squares 0.021 (results/final/f_items_summary.csv :: score_a_mean, score_lo_mean, score_hi_mean, gain_mean)
- table row 63 genes, within SNU33: additive 0.774, squares 0.796, pairs 0.817, gain after squares 0.021 (results/final/f_items_summary.csv :: score_a_mean, score_lo_mean, score_hi_mean, gain_mean)
- table row 63 genes, lopo all_heldout: additive 0.534, squares 0.581, pairs 0.565, gain after squares -0.016 (results/final/f_items_summary.csv :: score_a_mean, score_lo_mean, score_hi_mean, gain_mean)
- method constants (scripts/15_f_items.py): ceiling = 20 random half-splits (ceilings(..., n=20)), ridge alpha 1.0 (0.1 sensitivity), 5 repeats (NREP=5) and 3 seeds (SEEDS 0,1,2) within patient, 5 x 5 tile grid, 20 percent held out, at least 30 held-out cells per label (MIN_HELD), 9 non-myeloid neighbor types, 36 pairwise products, 348 genes, 63 + 285 genes, 4 held-out patients, 3 gene sets, 24 sign-agreement cases = 3 gene sets x 2 alphas x 4 patients
- lowfrac vs avgcomp, LOPO gain after squares: signs agree in 24 of 24 cases (3 gene sets x alpha 1.0 and 0.1 x 4 held-out patients), negative under both in 24 (results/final/f_items_summary.csv)
- November set-composition model minus pair-label model: 0.004, sd 0.016, higher in 2 of 5 folds (results/final/f_items_summary.csv :: setting=november_sherlock_run_before_decision)
- mean degree of the Delaunay-50 graph: 5.833 = cell-weighted mean over all 729,307 annotated cells of the 7 sections (not myeloid only), edges over 50 microns removed, per-section deg_mean from results/eda/section_summary.csv (graph_stats in spatialkit/graphs.py). Unweighted section mean 5.766, myeloid-weighted 5.796. Interim .tex says 5.8, INTERIM_REPORT.md says 5.7: 5.8 is correct. Isolated cells 0.19% (frac_zero_neighbors). The graph itself is not stored (obsp empty in spatial_input_myeloid.h5ad), so this is recomputed from the stored per-section statistics.
- interim baseline row 'linear on neighbor fractions': effect_r avgcomp 0.80 +- 0.01, lowfrac 0.80 +- 0.02; fraction of ceiling avgcomp 0.90 +- 0.04, lowfrac 0.88 +- 0.02 (results/interim/table_baselines_5fold.csv)
- interim baseline row 'linear on neighbor fractions [shuffled neighborhoods]': effect_r avgcomp -0.01 +- 0.07, lowfrac -0.07 +- 0.04; fraction of ceiling avgcomp -0.01 +- 0.08, lowfrac -0.07 +- 0.04 (results/interim/table_baselines_5fold.csv)
- interim baseline row 'linear on subtype + neighbor fractions [shuffled neighborhoods]': effect_r avgcomp 0.43 +- 0.22, lowfrac 0.45 +- 0.20; fraction of ceiling avgcomp 0.48 +- 0.24, lowfrac 0.49 +- 0.22 (results/interim/table_baselines_5fold.csv)
- SHERLOCK fold 0 held-out r (test_r), placebo runs: -0.17 to 0.08 (results/interim/table_sherlock_fold0.csv :: placebo=True, 4 runs)
- SHERLOCK fold 0 held-out r (test_r), real runs: 0.53 to 0.61 (results/interim/table_sherlock_fold0.csv :: placebo=False, 6 runs)
- nuclear table row my63 nuclear: additive 0.862 sd 0.014, squares gain (b minus a) 0.028 sd 0.013, folds positive (squares) 5 of 5, pairwise gain (c minus b) 0.0066 sd 0.0034, folds positive 5 of 5 (results/final/f_nuclear.csv (origin/main 1607e14) :: fraction_of_ceiling_mean/sd, pairwise_gain_mean/sd, n_folds_positive)
- nuclear table row my63 wholecell_depthmatched: additive 0.890 sd 0.018, squares gain (b minus a) 0.019 sd 0.010, folds positive (squares) 5 of 5, pairwise gain (c minus b) 0.0131 sd 0.0036, folds positive 5 of 5 (results/final/f_nuclear.csv (origin/main 1607e14) :: fraction_of_ceiling_mean/sd, pairwise_gain_mean/sd, n_folds_positive)
- nuclear table row my63 wholecell_full: additive 0.839 sd 0.014, squares gain (b minus a) 0.026 sd 0.014, folds positive (squares) 5 of 5, pairwise gain (c minus b) 0.0049 sd 0.0019, folds positive 5 of 5 (results/final/f_nuclear.csv (origin/main 1607e14) :: fraction_of_ceiling_mean/sd, pairwise_gain_mean/sd, n_folds_positive)
- nuclear table row non285 nuclear: additive 0.955 sd 0.032, squares gain (b minus a) 0.024 sd 0.003, folds positive (squares) 5 of 5, pairwise gain (c minus b) -0.0004 sd 0.0034, folds positive 3 of 5 (results/final/f_nuclear.csv (origin/main 1607e14) :: fraction_of_ceiling_mean/sd, pairwise_gain_mean/sd, n_folds_positive)
- nuclear table row non285 wholecell_depthmatched: additive 0.948 sd 0.021, squares gain (b minus a) 0.022 sd 0.002, folds positive (squares) 5 of 5, pairwise gain (c minus b) 0.0053 sd 0.0032, folds positive 5 of 5 (results/final/f_nuclear.csv (origin/main 1607e14) :: fraction_of_ceiling_mean/sd, pairwise_gain_mean/sd, n_folds_positive)
- nuclear table row non285 wholecell_full: additive 0.917 sd 0.015, squares gain (b minus a) 0.021 sd 0.005, folds positive (squares) 5 of 5, pairwise gain (c minus b) 0.0056 sd 0.0015, folds positive 5 of 5 (results/final/f_nuclear.csv (origin/main 1607e14) :: fraction_of_ceiling_mean/sd, pairwise_gain_mean/sd, n_folds_positive)
- nuclear vs depth-matched pairwise gain difference, 63 genes: 0.0065 = 1.9 nuclear sd, 1.8 depth-matched sd (results/final/f_nuclear.csv (origin/main 1607e14))
- nuclear matching (f_nuclear_notes.md): 347 of 348 panel genes matched, CEACAM8 absent, so the 285 set is 284 there; one thinning draw, seed 0
- interaction genes (SNU21, 5 folds): top 15 by delta_r2_mean contain 1 of the 63 myeloid-state genes (rank<=15, in_63) (results/final/interaction_genes.csv (origin/main 1607e14))
- interaction genes: 197 of 348 genes have a positive mean delta_r2, largest 0.021 (C3, sd 0.006, about 3.4 sd above 0) (results/final/interaction_genes.csv (origin/main 1607e14))
- ligand-receptor pairs on the panel: 34 complete CellChatDB.human pairs, 15 involve a myeloid-state gene (involves_myeloid_gene); CellChat commit 75253cd per lr_pairs.txt (results/final/lr_pairs.csv / lr_pairs.txt (origin/main 1607e14))
- SEA-AD neurons lowfrac all140 within donor: additive 1.185, n_genes 140, donors 27 (results/final/f_items_seaad.csv (origin/main 6211363) :: frac_ceiling_mean)
- SEA-AD neurons lowfrac all140 within donor: pairwise gain after squares -0.0099 sd over donors 0.0171, donors positive 6 of 27 (results/final/f_items_seaad.csv (origin/main 6211363) :: gain_mean, gain_sd_over_donors, donors_positive)
- SEA-AD neurons lowfrac all140 LODO: additive 0.873, n_genes 140, donors 27 (results/final/f_items_seaad.csv (origin/main 6211363) :: frac_ceiling_mean)
- SEA-AD neurons lowfrac all140 LODO: pairwise gain after squares 0.0139 sd over donors 0.0142, donors positive 23 of 27 (results/final/f_items_seaad.csv (origin/main 6211363) :: gain_mean, gain_sd_over_donors, donors_positive)
- SEA-AD neurons lowfrac focal_markers within donor: additive 1.172, n_genes 56, donors 27 (results/final/f_items_seaad.csv (origin/main 6211363) :: frac_ceiling_mean)
- SEA-AD neurons lowfrac focal_markers within donor: pairwise gain after squares -0.0093 sd over donors 0.0179, donors positive 7 of 27 (results/final/f_items_seaad.csv (origin/main 6211363) :: gain_mean, gain_sd_over_donors, donors_positive)
- SEA-AD neurons lowfrac focal_markers LODO: additive 0.848, n_genes 56, donors 27 (results/final/f_items_seaad.csv (origin/main 6211363) :: frac_ceiling_mean)
- SEA-AD neurons lowfrac focal_markers LODO: pairwise gain after squares 0.0132 sd over donors 0.0181, donors positive 22 of 27 (results/final/f_items_seaad.csv (origin/main 6211363) :: gain_mean, gain_sd_over_donors, donors_positive)
- SEA-AD neurons lowfrac other_markers within donor: additive 1.206, n_genes 70, donors 27 (results/final/f_items_seaad.csv (origin/main 6211363) :: frac_ceiling_mean)
- SEA-AD neurons lowfrac other_markers within donor: pairwise gain after squares -0.0098 sd over donors 0.0173, donors positive 7 of 27 (results/final/f_items_seaad.csv (origin/main 6211363) :: gain_mean, gain_sd_over_donors, donors_positive)
- SEA-AD neurons lowfrac other_markers LODO: additive 0.898, n_genes 70, donors 27 (results/final/f_items_seaad.csv (origin/main 6211363) :: frac_ceiling_mean)
- SEA-AD neurons lowfrac other_markers LODO: pairwise gain after squares 0.0135 sd over donors 0.0127, donors positive 22 of 27 (results/final/f_items_seaad.csv (origin/main 6211363) :: gain_mean, gain_sd_over_donors, donors_positive)
- SEA-AD neurons: lowfrac and avgcomp pairwise-gain signs agree in 6 of 6 cases (3 gene sets x within donor/LODO) (results/final/f_items_seaad.csv (origin/main 6211363))
- SEA-AD neuron marker sets: 56 neuron markers, 70 other-type markers, 14 in neither of 140 (f_items_seaad_gene_sets.csv n_genes)
- SEA-AD data (f_items_seaad_notes.md, 'What was matched'): 27 donors, 69 sections, 140 genes after dropping blank probes, Delaunay graph with edges over 100 um removed, controls within donor x supertype strata, marker threshold 0.3 log2 units, microglia as focal type has only 2 focal-marker genes (low signal), 1,887,729 cells
- SEA-AD microglia within donor gain -0.0209 (low signal, not used in text beyond the count of 2 focal markers)

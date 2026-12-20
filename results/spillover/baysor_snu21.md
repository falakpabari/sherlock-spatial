# Baysor correction on the whole SNU21 section (exploratory; not confirmatory, not preregistered)

Date 2026-12-20. VM falak-pabari-cll-cpu (32 vCPU, 67 GB RAM), Baysor 0.9.0 (cpp-0.9.0 linux-x86_64; tarball sha256 matched the published SHA256SUMS). One correction method on one section; nucleus-only is a different, cruder correction. Single section, so leave-one-patient-out does not apply; all scores are within SNU21 over 5 block folds (fold value = mean over 3 seeds), ridge alpha 1.0, lowfrac controls (avgcomp rows in baysor_snu21_table.csv).

## Settings (fixed in results/step6_pilot/PILOT.md, no tuning)
`baysor run -x x_location -y y_location -z z_location -g feature_name --qv-column qv --min-qv 20 -s 9.0 -m 10 --prior-segmentation-confidence 0.2 --n-clusters 4 --polygon-format none --count-matrix-format tsv --output-style parquet --skip-ncv-color -o seg_full transcripts.parquet :prior`
Input: all 40,277,906 transcripts of the section (0 unassigned in file), 40,105,818 on the 348 panel genes, 32,500,644 with qv >= 20 (what Baysor used). Prior = native cell code (:prior). cell_boundaries_3d.parquet deleted after the run.

## Runtime
Baysor wall 24 min 11 s, user CPU 13,859 s (959 percent CPU, default threads), peak RAM (max resident set size) 13.9 GB (/usr/bin/time -v). VM up about 1.0 h in total (05:39Z to 06:39Z). Baysor cells: 97,422 (native annotated cells 95,210); 392,503 qv>=20 transcripts unassigned (1.2 percent).

## Label transfer (scripts/spillover_2_build.py)
Rule as in the pilot: a Baysor cell takes the native cell holding most of its transcripts (majority native cell) and inherits that cell's authors' label for the neighbor composition (all cell types, from xenium_4samples_meta.data.csv, sample EGFR-4); a corrected cell is a focal (myeloid or microglia) cell only if it is the mutual best match of a native myeloid/microglia cell (one-to-one).
- Baysor cells whose majority native cell is annotated: 100.0 percent; majority share >= 0.5: 87.5 percent (median share 0.80).
- Native myeloid/microglia cells with a one-to-one corrected partner: 26,525 of 34,420 (77.1 percent; pilot crop 74.8 percent). Corrected focal cells: 26,525 (27.2 percent of Baysor cells); 26,370 have at least one annotated neighbor and enter the F suite (native: 34,321).
- Paired cells: median 82 percent of the corrected cell's transcripts lie in its native partner; median 79 percent of the native cell's transcripts lie in the corrected cell.
- Median transcripts per focal cell: native 334, nucleus-only 65, corrected 380. Mutual-best rate by authors' type (all types): label_transfer_by_type.csv (OPC 0.87, neurons 0.80, myeloid 0.77, oligodendrocyte 0.77, fibroblast 0.75, microglia 0.73, astrocyte 0.73, neoplastic 0.66, lymphoid 0.62, endothelial 0.61, pericytes 0.58).
- Neighbor fractions, pair labels and lowfrac/avgcomp controls were recomputed from the corrected cells (Delaunay-50 on Baysor centroids over all Baysor cells, annotated neighbors only; strata patient x af x celltype with >= 20 cells, 10 percent quantile). The 20 supported pair labels are taken from the stored 4-patient input because a single section cannot re-derive the rule (>= 200 cells in >= 3 patients).

## Sanity check: native counts rebuilt by this pipeline reproduce the existing SNU21 numbers
- All 34,321 stored SNU21 cells recovered, none extra. Counts rebuilt from transcripts (qv >= 20) equal the stored input X in 100 percent of entries and equal cell_feature_matrix.h5. Neighbor fractions max abs difference 0.0e+00; pert_lowfrac and pert_avgcomp labels equal in 100 percent.
- Additive fraction (lowfrac, alpha 1.0, sqrt ceiling) vs results/permuted_control.csv rows "SNU21 only": fold_own 348/63/285 = 0.8621/0.7673/0.8777 here vs 0.862075/0.767284/0.877666 in the table; fold_pooled (per-fold r, pooled ceiling, the adopted score) 0.8382/0.7306/0.8556 vs 0.838203/0.730600/0.855623 (differences below 1e-6; tolerance 1e-3). The driver also reproduces results/gbm_controls/raw_lowfrac_a1.0.csv SNU21 seed 0 rows exactly (max diff 0.0). The whole-cell rows are a valid baseline.

## Result, adopted score (per-fold r, pooled ceiling; lowfrac; 5 block folds within SNU21)
Fractions are r / sqrt-bound ceiling. Gain after squares = score(pairs) minus score(squares); shuffled-columns gain = same with the pair columns row-shuffled; net = gain minus shuffled gain. Permuted-expression null (expression rows permuted within the patient, ceiling of the real data): additive fraction with its r, and the null gain after squares.

| gene set | counts | additive | +squares | +squares+pairs | gain after squares (sd; folds>0 of 5) | shuffled-columns gain | net | permuted-expression null: additive fraction (r), gain |
|---|---|---|---|---|---|---|---|---|
| my63 | native_whole | 0.7306 | 0.7466 | 0.7518 | +0.0052 (0.0033; 5) | -0.0001 | +0.0053 | -0.0312 (-0.0306), -0.0239 |
| my63 | native_nuclear | 0.6548 | 0.6717 | 0.6783 | +0.0066 (0.0036; 5) | -0.0002 | +0.0068 | -0.0851 (-0.0817), +0.0337 |
| my63 | corrected | 0.7329 | 0.7459 | 0.7545 | +0.0086 (0.0028; 5) | +0.0001 | +0.0085 | -0.0187 (-0.0183), -0.0104 |
| non285 | native_whole | 0.8556 | 0.8732 | 0.8788 | +0.0056 (0.0013; 5) | -0.0001 | +0.0057 | +0.0246 (+0.0244), -0.0161 |
| non285 | native_nuclear | 0.7464 | 0.7652 | 0.7655 | +0.0003 (0.0016; 3) | -0.0001 | +0.0004 | -0.0121 (-0.0118), -0.0014 |
| non285 | corrected | 0.8072 | 0.8293 | 0.8376 | +0.0084 (0.0025; 5) | -0.0001 | +0.0085 | -0.0061 (-0.0060), -0.0146 |
| all348 | native_whole | 0.8382 | 0.8556 | 0.8611 | +0.0055 (0.0015; 5) | -0.0001 | +0.0055 | +0.0120 (+0.0119), -0.0179 |
| all348 | native_nuclear | 0.7127 | 0.7307 | 0.7332 | +0.0024 (0.0019; 4) | -0.0001 | +0.0026 | -0.0399 (-0.0385), +0.0115 |
| all348 | corrected | 0.7924 | 0.8128 | 0.8212 | +0.0084 (0.0022; 5) | -0.0001 | +0.0085 | -0.0093 (-0.0092), -0.0133 |

Same with per-fold own ceiling (the paper baseline scoring):

| gene set | counts | additive | +squares | +squares+pairs | gain after squares (sd; folds>0 of 5) | shuffled-columns gain | net | permuted-expression null: additive fraction (r), gain |
|---|---|---|---|---|---|---|---|---|
| my63 | native_whole | 0.7673 | 0.7914 | 0.7960 | +0.0047 (0.0018; 5) | -0.0000 | +0.0047 | -0.0199 (-0.0191), -0.0294 |
| my63 | native_nuclear | 0.7283 | 0.7521 | 0.7578 | +0.0057 (0.0031; 5) | -0.0001 | +0.0058 | -0.0831 (-0.0699), +0.0351 |
| my63 | corrected | 0.7832 | 0.7968 | 0.8046 | +0.0078 (0.0039; 5) | +0.0001 | +0.0077 | -0.0308 (-0.0266), -0.0079 |
| non285 | native_whole | 0.8777 | 0.8980 | 0.9034 | +0.0054 (0.0014; 5) | -0.0001 | +0.0055 | +0.0181 (+0.0173), -0.0131 |
| non285 | native_nuclear | 0.8197 | 0.8403 | 0.8400 | -0.0003 (0.0029; 3) | -0.0001 | -0.0001 | -0.0024 (-0.0018), -0.0047 |
| non285 | corrected | 0.8474 | 0.8719 | 0.8798 | +0.0079 (0.0017; 5) | -0.0001 | +0.0080 | -0.0013 (-0.0009), -0.0200 |
| all348 | native_whole | 0.8621 | 0.8830 | 0.8882 | +0.0052 (0.0016; 5) | -0.0001 | +0.0053 | +0.0096 (+0.0091), -0.0163 |
| all348 | native_nuclear | 0.7850 | 0.8066 | 0.8083 | +0.0017 (0.0032; 3) | -0.0001 | +0.0018 | -0.0319 (-0.0274), +0.0091 |
| all348 | corrected | 0.8346 | 0.8570 | 0.8649 | +0.0079 (0.0012; 5) | -0.0000 | +0.0079 | -0.0083 (-0.0072), -0.0168 |

No fraction exceeds 1 (max 0.923). avgcomp controls are in baysor_snu21_table.csv (adopted score: corrected gain +0.008 to +0.009 in 5 of 5 folds for every gene set; whole-cell +0.005 to +0.006; nucleus-only +0.001 to +0.004).

## Reading (exploratory)
- The gain after squares stays positive and the shuffled-columns gain stays near 0 for whole-cell and Baysor-corrected counts, so net is about equal to gain: 63 genes +0.0053 whole-cell vs +0.0085 corrected; 285 genes +0.0057 vs +0.0085; 348 genes +0.0055 vs +0.0085 (adopted score). Corrected is larger by about 0.003, comparable to fold sd (0.002 to 0.003), and folds are not independent. Nucleus-only gain is +0.0066 for 63 genes (5 of 5 folds) but only +0.0003 for 285 genes (3 of 5) and +0.0024 for 348 genes (4 of 5).
- Additive fraction falls with correction: 348 genes 0.838 whole-cell, 0.792 corrected, 0.713 nucleus-only. The corrected rows use a different cell set (26,370 vs 34,321 focal cells, one-to-one pairs only) and their own ceiling, so rows are not on identical cells.
- Permuted-expression null: null additive r is small (|r| at most 0.08, largest for nucleus-only 63 genes). Null gain after squares is negative for whole-cell and corrected (-0.008 to -0.029), but positive for nucleus-only 63 genes (+0.034 adopted, +0.035 own ceiling) and 348 genes (+0.012, +0.009), larger than the real nucleus-only gain (+0.0066 and +0.0024), so the nucleus-only gains cannot be told from noise.
- Not conclusions about the paper hypothesis: one section, one patient, one method with fixed settings; unpaired focal cells (23 percent) are dropped and may differ systematically from paired ones (not examined).

## Caveats
Baysor is one correction method; nucleus-only is another; ProSeg or other tools may differ. Label transfer assumes the majority native cell carries the type of the corrected cell; mixed cells keep one label. The graph for corrected cells uses Baysor centroids (mean transcript position), not native centroids. Authors' labels were downloaded on the laptop (Zenodo blocks the VM IP) and copied to the VM; md5 9e6dffd6e51b3585036c2afba0d8b8ff matched. The paper-branch spatialkit was used (the one that produced the existing tables), not spatialkit-unify. Everything is exploratory.

Files: baysor_snu21_table.csv (all controls, scorings, gene sets), raw/ (per-fold raw scores), label_transfer.json, label_transfer_by_type.csv, baysor_time.txt, baysor_run_params.toml, transcripts_info.json. Scripts: scripts/spillover_1_transcripts.py, spillover_2_build.py, spillover_3_fsuite.py, spillover_4_table.py.


# Follow-up (second VM session, 2026-12-20; exploratory)

Same pipeline, adopted score (per-fold r, pooled ceiling), lowfrac, alpha 1.0, 5 block folds within SNU21, 3 seeds. All numbers below come from the same input cells and code as the table above; fold sd is over 5 folds.

## 2a. Interaction genes (scripts/spillover_5_interaction.py; method of scripts/07_interaction_genes.py: per-gene held-out R2 of +squares+pairs minus +squares, mean over seeds then folds, 348 genes)
Top 15 genes by delta R2, share of other-type markers and one-sided hypergeometric enrichment p (population = the 348 panel genes; successes = the other-type set; same test as scripts/followup_e_summary.py). Primary set definition: the authors' 63 myeloid-state / 285 other split. Rules A and B (results/gene_sets_reference.csv, tissue gbm, the exploratory xenium_window reference) are given alongside.

| counts | other-type in top 15, authors' 285 (primary), p | other rule A (165 genes), p | other rule B (69 genes), p |
|---|---|---|---|
| whole-cell | 14/15 (exp 12.3), p=0.21 | 6/15 (exp 7.1), p=0.80 | 2/15 (exp 3.0), p=0.83 |
| corrected (Baysor, prior 0.2) | 12/15 (exp 12.3), p=0.72 | 7/15 (exp 7.1), p=0.62 | 2/15 (exp 3.0), p=0.83 |
| nucleus-only | 11/15 (exp 12.3), p=0.89 | 5/15 (exp 7.1), p=0.92 | 3/15 (exp 3.0), p=0.60 |
| corrected, prior confidence 0 | 13/15 (exp 12.3), p=0.47 | 6/15 (exp 7.1), p=0.80 | 1/15 (exp 3.0), p=0.97 |
| whole-cell thinned to nuclear depth | 13/15 (exp 12.3), p=0.47 | 8/15 (exp 7.1), p=0.42 | 2/15 (exp 3.0), p=0.83 |
| corrected thinned to nuclear depth | 12/15 (exp 12.3), p=0.72 | 5/15 (exp 7.1), p=0.92 | 2/15 (exp 3.0), p=0.83 |

Top 15 genes:
- whole-cell: C3 GFAP CHI3L1 CLU MBP A2M ESM1 PLVAP MCAM ACTA2 VCAN NOTCH3 CCL2 ALDOC MYLK
- corrected (Baysor, prior 0.2): GFAP C3 CLU CHI3L1 MBP SERPINA3 VCAN TUBB2B CCL2 A2M IGSF6 PLP1 COL1A1 PTGDS CD52
- nucleus-only: CHI3L1 VCAN C3 NOTCH3 COL4A1 CCL3L1 HLA-DRA A2M POSTN IGSF6 CX3CR1 COL1A1 CPM C1R CCL2
- corrected, prior confidence 0: GFAP CLU C3 MBP CHI3L1 SERPINA3 CCL2 TUBB2B VCAN A2M PLP1 PTGDS IGSF6 COL1A1 GSN
- whole-cell thinned to nuclear depth: PLVAP ACTA2 COL4A1 C3 CHI3L1 GFAP NOTCH3 VCAN MBP MCAM THY1 IGSF6 CD93 AQP4 ESM1
- corrected thinned to nuclear depth: GFAP C3 VCAN CHI3L1 MBP IGSF6 CCL2 A2M COL1A1 FBLN1 CLU GPNMB IGFBP5 BCAN TIMP1

Whole-cell: 14 of 15 are other-type genes (expected 12.3 by chance; p 0.21). Corrected: 12 of 15 (p 0.72). With 285 of 348 genes being other-type, a share of 12 to 14 of 15 is what chance gives, so none of the lists is enriched; the whole-cell list overlaps the corrected top 15 in 8 genes, the nucleus-only list in 6. Full lists, sd and fold counts: followup/interaction_genes_snu21.csv, followup/interaction_genes_snu21_thin.csv; all tests: followup/interaction_top15_tests.csv, followup/interaction_top15_tests_thin.csv.

## 2b. Equal depth (scripts/spillover_6_thin.py)
Whole-cell counts of each native focal cell were thinned to that cell's nuclear total, and corrected counts of each paired focal cell to the nuclear total of its native partner (multivariate hypergeometric, rng seed 0, as scripts/06_nuclear.py; the nucleus-only row is the existing one). Median transcripts per focal cell after matching: whole-cell thinned 65, nucleus-only 65, corrected thinned 74 (unthinned: whole-cell 335, corrected 382). Corrected cells capped at their own total: 17; corrected cells with a zero target: 16; native cells with zero nuclear counts: 93. Cells: whole-cell and nucleus-only 34,321; corrected 26,370 (not identical cell sets).

| gene set | counts | additive | +squares | +squares+pairs | gain after squares (sd; folds>0 of 5) | shuffled-columns gain | net | permuted-expression null: additive r, gain |
|---|---|---|---|---|---|---|---|---|
| my63 | whole-cell thinned | 0.6780 | 0.6889 | 0.6980 | +0.0090 (0.0031; 5) | -0.0000 | +0.0091 | -0.0739, +0.0045 |
| my63 | nucleus-only | 0.6548 | 0.6717 | 0.6783 | +0.0066 (0.0036; 5) | -0.0002 | +0.0068 | -0.0817, +0.0337 |
| my63 | corrected thinned | 0.6727 | 0.6842 | 0.6950 | +0.0108 (0.0046; 5) | -0.0002 | +0.0110 | +0.0220, +0.0021 |
| non285 | whole-cell thinned | 0.8273 | 0.8463 | 0.8515 | +0.0052 (0.0014; 5) | +0.0000 | +0.0052 | -0.0050, -0.0069 |
| non285 | nucleus-only | 0.7464 | 0.7652 | 0.7655 | +0.0003 (0.0016; 3) | -0.0001 | +0.0004 | -0.0118, -0.0014 |
| non285 | corrected thinned | 0.7735 | 0.7941 | 0.7991 | +0.0050 (0.0018; 5) | -0.0001 | +0.0051 | +0.0390, -0.0129 |
| all348 | whole-cell thinned | 0.7970 | 0.8146 | 0.8202 | +0.0057 (0.0014; 5) | +0.0000 | +0.0057 | -0.0295, -0.0030 |
| all348 | nucleus-only | 0.7127 | 0.7307 | 0.7332 | +0.0024 (0.0019; 4) | -0.0001 | +0.0026 | -0.0385, +0.0115 |
| all348 | corrected thinned | 0.7444 | 0.7626 | 0.7692 | +0.0066 (0.0026; 5) | -0.0001 | +0.0067 | +0.0325, -0.0071 |

## 2c. Baysor with prior confidence 0 (full section)
Run: same command as above with `--prior-segmentation-confidence 0` (the `:prior` column is still passed, so the native cells only initialize the sampler; with confidence 0 they carry no weight in the model). Wall 24 min 50 s, user CPU 14,096 s, peak RAM 13.9 GB. Baysor cells 101,205 (prior 0.2: 97,422); unassigned qv>=20 transcripts 395,254. Label transfer by the same rule: majority share >= 0.5 84.5 percent (median 0.78); mutual-best rate of native myeloid cells 0.711 (microglia 0.663; native myeloid + microglia pairing 70.6 percent, 24,315 cells, vs 77.1 percent at prior 0.2); 24,179 focal cells in the input.

| gene set | counts | additive | +squares | +squares+pairs | gain after squares (sd; folds>0 of 5) | shuffled-columns gain | net | permuted-expression null: additive r, gain |
|---|---|---|---|---|---|---|---|---|
| my63 | whole-cell | 0.7306 | 0.7466 | 0.7518 | +0.0052 (0.0033; 5) | -0.0001 | +0.0053 | -0.0306, -0.0239 |
| my63 | corrected (prior 0.2) | 0.7329 | 0.7459 | 0.7545 | +0.0086 (0.0028; 5) | +0.0001 | +0.0085 | -0.0183, -0.0104 |
| my63 | corrected (prior 0) | 0.7461 | 0.7529 | 0.7643 | +0.0114 (0.0031; 5) | +0.0001 | +0.0113 | +0.0139, +0.0099 |
| non285 | whole-cell | 0.8556 | 0.8732 | 0.8788 | +0.0056 (0.0013; 5) | -0.0001 | +0.0057 | +0.0244, -0.0161 |
| non285 | corrected (prior 0.2) | 0.8072 | 0.8293 | 0.8376 | +0.0084 (0.0025; 5) | -0.0001 | +0.0085 | -0.0060, -0.0146 |
| non285 | corrected (prior 0) | 0.8025 | 0.8239 | 0.8322 | +0.0084 (0.0038; 5) | -0.0000 | +0.0084 | -0.0123, +0.0028 |
| all348 | whole-cell | 0.8382 | 0.8556 | 0.8611 | +0.0055 (0.0015; 5) | -0.0001 | +0.0055 | +0.0119, -0.0179 |
| all348 | corrected (prior 0.2) | 0.7924 | 0.8128 | 0.8212 | +0.0084 (0.0022; 5) | -0.0001 | +0.0085 | -0.0092, -0.0133 |
| all348 | corrected (prior 0) | 0.7910 | 0.8095 | 0.8184 | +0.0089 (0.0036; 5) | -0.0000 | +0.0089 | -0.0056, +0.0044 |

## Reading (exploratory, unresolved)
The data do not settle whether spillover from neighbouring cells is the source of the interaction gain. The gain after squares is positive in 5 of 5 folds and the shuffled-columns control is near 0 for whole-cell counts (+0.005), for Baysor-corrected counts at both prior settings (+0.008 to +0.011), and for depth-matched whole-cell and corrected counts (+0.005 to +0.011), so it is not removed by reassigning transcripts between cells; corrected gains are about 0.003 larger than whole-cell gains, which is within one fold sd (0.002 to 0.004, with folds that are not independent), and the corrected cells are a different 77 percent of the focal cells with their own ceiling, so differences between rows are not interpretable as an effect of correction. The nucleus-only gains (+0.0003 to +0.0066) are smaller for 285 and 348 genes but not at equal depth for 63 genes (+0.0066 vs +0.0090 for thinned whole-cell), and the permuted-expression null for nucleus-only is positive (+0.034 for 63 genes, +0.012 for 348), so nucleus-only gains are not distinguishable from their null. The interaction-gene lists change with the counts (8 of 15 genes shared between whole-cell and corrected, 6 with nucleus-only, 10 with thinned whole-cell) and carry no enrichment of other-type genes under the authors' split or rules A and B (p 0.21 to 0.97), so they neither support nor rule out a spillover account. One correction method, one section, one patient, fixed settings; nothing here is confirmatory.

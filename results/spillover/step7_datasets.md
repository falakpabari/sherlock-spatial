# Step 7 pilot: GBM-Space Xenium, 3 tumours (exploratory; not preregistered; not confirmatory)

Date 2026-12-20. Dataset: de Jong et al., Nature 2026, BioStudies S-BIAD2898, 315-plex, CC BY 4.0. Owner-approved download of exactly three section files (AT10-BRA-5-FO-4 1,668,325,718 B; AT4-BRA-5-FO-2 2,273,776,362 B; AT13-BRA-3-FO-1 2,729,989,728 B; sizes equal the server's Content-Length; no checksum is published for these files) plus the README and file-list TSV. Three tumours, one section each, so "patient" = tumour and leave-one-tumour-out has only 3 folds: this is a very small number of units, and nothing here supports a claim. Everything is exploratory.

## Preparation (scripts/spillover_7_gbmspace_read.py, spillover_8_gbmspace_build.py)
- Cells x genes from tables/table of each SpatialData zip (read in place; Zarr v3): AT10 69,619 cells, AT4 126,738, AT13 76,292; 315 genes (same panel in all three); x/y from x_centroid/y_centroid.
- Labels: `predicted_cell_type` (Tangram transfer from the patient-matched snRNA reference; the table holds the coarse-level classes). Mapped to the repo design: Macrophages -> myeloid (focal); all malignant classes -> neoplastic; Astrocytes, Lymphocytes (this class includes dendritic cells in the reference), Neurons (Exc and Inh, merged), Oligodendrocytes, OPCs, Vascular-associated (endothelial, pericytes, VLMC) -> other types. Mapping from the snRNA obs hierarchy of GBM_space_snRNA.h5ad (results/spillover/step7/label_map.csv).
- Focal cells with at least one annotated Delaunay-50 neighbor: AT10 2,623; AT4 5,645; AT13 5,596 (13,864 total; SNU21 has 34,321). Only 5 pair labels are supported (>= 200 cells in all 3 tumours: OPC+neoplastic, astrocyte+neoplastic, neoplastic, neoplastic+neurons, neoplastic+oligodendrocyte), so each fold sees about 4 to 5 labels (SNU21: about 17); lowfrac controls 1,531.
- Granulocytes: the reference and the tables contain no neutrophil, mast-cell or granulocyte class (myeloid = Macrophages only), so the focal split with and without granulocytes cannot be run for this dataset.
- Neighbor graph, composition, pair labels, lowfrac/avgcomp controls: as scripts/02_build_input.py (no anatomical-feature label here: stratum = tumour x cell type).

## Gene sets (docs/GENE_SETS.md; reference = results/gene_sets_reference.csv, tissue gbm, xenium_window_exploratory; applied to the 315-gene panel)
Only 87 of the 315 panel genes are in the 348-gene reference, so the rule sets are small. Rule A: focal 17, other 44 (both at least 15: run). Rule B: focal 10, other 24 (focal side fewer than 15 genes: STOP RULE, rule B is represented by the all-genes analysis only). Extra, not a rule: the authors' split intersected with the panel (63-set: 25, 285-set: 62). "all" = all 315 genes.

## Results, lowfrac, ridge alpha 1.0, fractions of the sqrt ceiling; mean over the 3 tumours
Per tumour: 5 block folds x 3 seeds; fold value = mean over seeds. Gain after squares = score(pairs) minus score(squares); shuffled-columns gain = same with the pair columns row-shuffled; net = gain minus shuffled gain. Null = expression rows permuted within tumour (ceiling of the real data). The table also exists as step7_datasets.csv (adds the own-ceiling scoring, avgcomp controls, placebo, net positives).

Within tumour, per-fold r with pooled ceiling (the adopted score):

| gene set (size) | additive fraction | gain after squares | shuffled-columns gain | net | tumours positive (gain, of 3) | null gain | null additive r | any fraction above 1 |
|---|---|---|---|---|---|---|---|---|
| all (315) | 0.7278 | +0.0026 | -0.0011 | +0.0037 | 3 | -0.0157 | +0.0368 | no |
| other_A (44) | 0.7395 | +0.0030 | -0.0026 | +0.0056 | 3 | -0.0181 | +0.0811 | no |
| focal_A (17) | 0.6625 | +0.0006 | +0.0019 | -0.0013 | 2 | -0.0175 | -0.0071 | no |
| authors_285 (62) | 0.7704 | +0.0026 | -0.0021 | +0.0047 | 3 | -0.0097 | +0.0739 | no |
| authors_63 (25) | 0.6566 | +0.0034 | +0.0023 | +0.0011 | 2 | -0.0235 | +0.0088 | no |

Leave one tumour out (3 folds; whole held-out tumour):

| gene set (size) | additive fraction | gain after squares | shuffled-columns gain | net | tumours positive (gain, of 3) | null gain | null additive r | any fraction above 1 |
|---|---|---|---|---|---|---|---|---|
| all (315) | 0.5600 | -0.0007 | +0.0063 | -0.0069 | 1 | +0.0021 | -0.0355 | no |
| other_A (44) | 0.2925 | -0.0098 | -0.0023 | -0.0076 | 1 | +0.0017 | -0.0340 | no |
| focal_A (17) | 0.5496 | +0.0045 | +0.0143 | -0.0098 | 2 | -0.0051 | -0.0279 | no |
| authors_285 (62) | 0.5192 | -0.0053 | +0.0038 | -0.0091 | 1 | +0.0103 | -0.0656 | no |
| authors_63 (25) | 0.5471 | +0.0017 | +0.0110 | -0.0093 | 1 | -0.0036 | -0.0435 | no |

Within tumour, own ceiling (paper baseline scoring):

| gene set (size) | additive fraction | gain after squares | shuffled-columns gain | net | tumours positive (gain, of 3) | null gain | null additive r | any fraction above 1 |
|---|---|---|---|---|---|---|---|---|
| all (315) | 0.8758 | +0.0032 | -0.0016 | +0.0048 | 3 | -0.0043 | +0.0481 | no |
| other_A (44) | 0.8715 | +0.0066 | -0.0037 | +0.0102 | 3 | -0.0034 | +0.0360 | no |
| focal_A (17) | 0.9021 | -0.0070 | +0.0021 | -0.0091 | 2 | -0.0089 | +0.0473 | no |
| authors_285 (62) | 0.9041 | +0.0061 | -0.0019 | +0.0080 | 3 | +0.0003 | +0.0379 | no |
| authors_63 (25) | 0.8817 | -0.0016 | +0.0004 | -0.0020 | 2 | -0.0142 | +0.0595 | no |

Per tumour, within, adopted score:

| gene set | tumour | additive | gain after squares (sd; folds>0 of 5) | shuffled | net | null gain | null additive r |
|---|---|---|---|---|---|---|---|
| all | AT10 | 0.3946 | +0.0049 (0.0053; 4) | -0.0033 | +0.0082 | -0.0028 | +0.0193 |
| all | AT13 | 0.9414 | +0.0007 (0.0003; 5) | -0.0000 | +0.0007 | -0.0234 | +0.0381 |
| all | AT4 | 0.8475 | +0.0022 (0.0015; 5) | +0.0001 | +0.0021 | -0.0210 | +0.0531 |
| authors_285 | AT10 | 0.4590 | +0.0046 (0.0053; 4) | -0.0064 | +0.0111 | +0.0073 | +0.0462 |
| authors_285 | AT13 | 0.9532 | +0.0009 (0.0014; 4) | +0.0001 | +0.0008 | -0.0130 | +0.0762 |
| authors_285 | AT4 | 0.8990 | +0.0023 (0.0021; 4) | +0.0001 | +0.0022 | -0.0234 | +0.0993 |
| authors_63 | AT10 | 0.2745 | -0.0027 (0.0317; 2) | +0.0074 | -0.0101 | +0.0061 | +0.0104 |
| authors_63 | AT13 | 0.8717 | +0.0058 (0.0022; 5) | -0.0005 | +0.0063 | -0.0389 | -0.0924 |
| authors_63 | AT4 | 0.8235 | +0.0072 (0.0059; 5) | +0.0000 | +0.0072 | -0.0377 | +0.1084 |
| focal_A | AT10 | 0.2846 | -0.0071 (0.0401; 2) | +0.0061 | -0.0132 | +0.0136 | -0.0210 |
| focal_A | AT13 | 0.8714 | +0.0028 (0.0035; 4) | -0.0005 | +0.0033 | -0.0192 | -0.0876 |
| focal_A | AT4 | 0.8314 | +0.0061 (0.0077; 4) | +0.0002 | +0.0059 | -0.0471 | +0.0873 |
| other_A | AT10 | 0.4102 | +0.0054 (0.0077; 4) | -0.0079 | +0.0133 | -0.0120 | +0.0468 |
| other_A | AT13 | 0.9521 | +0.0007 (0.0022; 3) | +0.0001 | +0.0007 | -0.0217 | +0.0747 |
| other_A | AT4 | 0.8562 | +0.0030 (0.0028; 4) | +0.0001 | +0.0029 | -0.0207 | +0.1219 |

Per held-out tumour, leave-one-tumour-out:

| gene set | held-out tumour | additive | gain after squares | shuffled | net | placebo |
|---|---|---|---|---|---|---|
| all | AT10 | 0.5792 | -0.0032 | +0.0136 | -0.0168 | +0.1274 |
| all | AT13 | 0.4785 | -0.0006 | +0.0046 | -0.0052 | -0.0930 |
| all | AT4 | 0.6222 | +0.0019 | +0.0006 | +0.0012 | +0.0421 |
| other_A | AT10 | 0.3969 | +0.0081 | +0.0068 | +0.0014 | -0.0039 |
| other_A | AT13 | 0.0392 | -0.0032 | +0.0009 | -0.0040 | -0.0543 |
| other_A | AT4 | 0.4415 | -0.0344 | -0.0144 | -0.0200 | -0.0572 |
| focal_A | AT10 | 0.7192 | -0.0069 | +0.0276 | -0.0345 | +0.2067 |
| focal_A | AT13 | 0.4984 | +0.0024 | +0.0012 | +0.0012 | +0.1612 |
| focal_A | AT4 | 0.4312 | +0.0180 | +0.0142 | +0.0038 | -0.0628 |
| authors_285 | AT10 | 0.5588 | +0.0040 | +0.0149 | -0.0109 | +0.0881 |
| authors_285 | AT13 | 0.3380 | -0.0013 | +0.0035 | -0.0048 | -0.0941 |
| authors_285 | AT4 | 0.6608 | -0.0185 | -0.0069 | -0.0116 | +0.0135 |
| authors_63 | AT10 | 0.6246 | -0.0178 | +0.0182 | -0.0360 | +0.2316 |
| authors_63 | AT13 | 0.4823 | -0.0001 | +0.0022 | -0.0024 | +0.1384 |
| authors_63 | AT4 | 0.5346 | +0.0231 | +0.0126 | +0.0105 | +0.0047 |

## Reading and caveats
- Gains after squares are small (+0.000 to +0.007) and not consistently positive: positive in 3 of 3 tumours for all, other rule A and the authors' 285 set, in 2 of 3 for the focal sets; fold sd (0.0003 to 0.04) is as large as the gains for AT10. In leave-one-tumour-out the gain is positive in only 1 of 3 held-out tumours for all genes and the net (gain minus shuffled) is negative for every set.
- The shuffled-columns control is not near 0 here as it is in SNU21 (lopo shuffled gains up to +0.014), and the permuted-expression null of the additive score is not near 0 within tumour (null r +0.04 to +0.08 for the non-focal sets), and the placebo fraction reaches 0.10 to 0.12 in leave-one-tumour-out. With 4 to 5 labels per fold the label-by-gene effect matrix has few rows, so correlations and ceilings are unstable; fractions are not comparable with SNU21 (about 17 labels).
- Fractions above 1 occur at fold level in the own-ceiling scoring (max 1.077: authors_63 AT4, focal_A AT13, focal_A AT4); none at tumour level; pooled-ceiling scoring max 0.964.
- AT10 has only 2,623 focal cells; AT13's additive fraction is 0.94 to 0.98, close to ceiling, where gains cannot be resolved.
- Not run: with/without granulocytes (no such class), rule B gene sets (stop rule), panel genes outside the 348 reference (excluded from rule sets). The label transfer is Tangram from a reference, not an expert annotation. Exploratory; 3 tumours; not preregistered.

Files: step7_datasets.csv, step7/table_gbmspace.csv (all controls and scorings), step7/raw_gbmspace.csv, step7/gene_sets_report.json, step7/build_summary.json, step7/label_map.csv, step7_needs_approval.md (earlier; the three files named there were approved and downloaded for this pilot).

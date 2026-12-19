# Inspection: Zenodo 16703438 processed_xenium_slides.h5ad (Phase A, step 4)

Labels, metadata and coordinates only; no expression values, model fits or outcomes were looked at. File md5 8f96dcd7211d073e60998a4170c36a8e (matches the Zenodo API), 2,190,647,732 B. Stored outside the repo in ~/Desktop/BMCS4480/sherlock-spatial-data/external/zenodo_16703438/ (not committed). Companion files downloaded: slide_1..4_celltypes.csv (md5 verified), Xenium_Metadata.xlsx (md5 verified).

## Shape and fields
- 1,032,994 cells x 366 genes (all 'Gene Expression'). X is a CSR matrix; there is also a layers['counts'] (contents not inspected in Phase A). obsm: X_pca, X_pca_harmony, X_umap, spatial.
- Panel = 266 predesigned Xenium Human Brain genes + the custom 100-gene panel (the 'Gene panel' sheet lists 99 non-empty names). Panel size 366.
- obs columns: cell_id, QC columns (transcript_counts, total_counts, cell_area, nucleus_area, ...), Donor, Brain.Region, Disease.Group, ADNC, Braak stage, CERAD, Thal, Brain.Weight, Race, PMI, APOE_class, RIN, spatial_x, spatial_y, slide, metadata (section id slideN_donor_region_group), grey_matter_area, layers1, celltypes, custom_major_celltype_prediction, major_celltypes_leiden, major_celltypes_custom_prediction, major_celltypes_ingest, major_celltypes_DNN, ensemble_label, prediction_confidence, consensus_confidence, top_transcripts, matched_transcripts.
- obs_names are NOT unique across slides (cell_id suffix); use positions.

## Coordinates
obsm['spatial'] = per-slide coordinates in microns (slide-level offset; spatial_x/spatial_y in obs are per-section-shifted copies and disagree in x). Evidence for microns: median nearest-neighbour distance per section 9.9 to 11.3 um (99th percentile 29 to 39 um); median cell_area 83 um^2. Each section occupies its own non-overlapping bounding box within its slide, so graphs are built per section.

## Sections
22 sections (metadata column), 8 donors. Besides BA9 and BA17 there are also BA18 sections (6 sections, 49,264 cells; BA18 is NOT in Xenium_Metadata.xlsx, which lists 16 BA9/BA17 sections). BA9 447,831 cells, BA17 535,899.

| Donor | Group | Braak (sheet and obs agree) | Slide | BA9 cells | BA17 cells | BA18 cells | Total |
|---|---|---|---|---|---|---|---|
| 85 | control | 0 | slide2 | 61377 | 57203 | 14690 | 133270 |
| 90 | control | 0 | slide3 | 50656 | 63950 | 6070 | 120676 |
| 302 | control | III | slide4 | 70013 | 53797 | 2920 | 126730 |
| 304 | control | III | slide1 | 17440 | 111017 | 0 | 128457 |
| 98 | AD | VI | slide1 | 96534 | 46194 | 5721 | 148449 |
| 99 | AD | VI | slide4 | 67901 | 74344 | 0 | 142245 |
| 192 | AD | VI | slide2 | 45152 | 52190 | 2241 | 99583 |
| 194 | AD | VI | slide3 | 38758 | 77204 | 17622 | 133584 |

Braak per Xenium_Metadata.xlsx: 85 = 0, 90 = 0, 302 = III, 304 = III, 98/99/192/194 = VI. Donors 302 and 304 are 'Braak III', not 'controls' in this project (ADNC A1B2C0 and A0B2C0).

Per-section counts:

| Section | Cells |
|---|---|
| slide1_304_BA17_control | 111017 |
| slide1_98_BA9_AD | 96534 |
| slide3_194_BA17_AD | 77204 |
| slide4_99_BA17_AD | 74344 |
| slide4_302_BA9_control | 70013 |
| slide4_99_BA9_AD | 67901 |
| slide3_90_BA17_control | 63950 |
| slide2_85_BA9_control | 61377 |
| slide2_85_BA17_control | 57203 |
| slide4_302_BA17_control | 53797 |
| slide2_192_BA17_AD | 52190 |
| slide3_90_BA9_control | 50656 |
| slide1_98_BA17_AD | 46194 |
| slide2_192_BA9_AD | 45152 |
| slide3_194_BA9_AD | 38758 |
| slide3_194_BA18_AD | 17622 |
| slide1_304_BA9_control | 17440 |
| slide2_85_BA18_control | 14690 |
| slide3_90_BA18_control | 6070 |
| slide1_98_BA18_AD | 5721 |
| slide4_302_BA18_control | 2920 |
| slide2_192_BA18_AD | 2241 |

## Label vocabulary
The final per-cell label is `celltypes` (45 categories). Labels are a mix of manual curation, heuristics, a SpatialID DNN trained on SEA-AD DLPFC and ingest transfer from the authors' snRNA-seq (per the record description), so they are not independent of SEA-AD.

`celltypes`:

| Category | Cells |
|---|---|
| Oligodendrocytes | 249283 |
| Astrocytes | 145011 |
| unknown | 140936 |
| Endothelial | 79097 |
| Ex2:[CUX2-RORB-GLIS3-LRRC2] | 68489 |
| Microglia | 56153 |
| Ex1:[CUX2-SERPINE2-LAMP5] | 38053 |
| OPC | 30280 |
| Pericytes | 26903 |
| Ex10:[RORB-TLL1-PCP4-TYR] | 23693 |
| Ex12:[THEMIS-PRRX1] | 21296 |
| Ex5:[RORB-CUX2-EYA4] | 19344 |
| Ex16:[FEZF2-SYT6] | 17363 |
| Vascular | 14001 |
| In1:[LHX6-PVALB-CLMN] | 13113 |
| Ex9:[RORB-TLL1-PCP4-MID1] | 8824 |
| In19:[ADARB2-CALB2-SCML4] | 8784 |
| Ex7:[RORB-GABRG1] | 7865 |
| Ex8:[RORB-TLL1-TMTC4] | 7471 |
| In6:[LHX6-SST-SLC9A2] | 7338 |
| In2:[LHX6-PVALB-MEPE] | 7027 |
| Ex3:[CUX2-RORB-GLIS3-SV2C] | 6130 |
| Ex13:[THEMIS-POSTN] | 5323 |
| Ex11:[RORB-ADGRL4] | 4691 |
| In11:[ADARB2-LAMP5-KIT] | 3792 |
| Ex17:[FEZF2-ZFHX3-SEMA3D] | 3033 |
| Ex14:|FEZF2-HTR2C] | 2133 |
| In17:[ADARB2-VIP-ABI3BP] | 1805 |
| In10:[LHX6-ADARB2-LAMP5-HCRTR2] | 1717 |
| In9:[LHX6-SST-NPY] | 1666 |
| In3:[LHX6-PVALB-COL15A1] | 1582 |
| Ex6:[RORB-MME] | 1508 |
| In12:[ADARB2-LAMP5-NDNF] | 1465 |
| Ex18:[FEZF2-ZFHX3-SCUBE1] | 1168 |
| In7:[LHX6-SST-B3GAT2] | 1062 |
| Ex15:[FEZF2-ADRA1A] | 1033 |
| In13:[ADARB2-SYT6] | 822 |
| In4:[LHX6-SST-MSR1] | 785 |
| In14:[ADARB2-SEMA3C] | 757 |
| In18:[ADARB2-VIP-EXPH5] | 749 |
| In5:[LHX6-SST-SPON1] | 454 |
| In16:[ADARB2-VIP-TAC3-NRP1] | 437 |
| Ex4:[CUX2-RORB-COL5A2-CLMN] | 258 |
| In15:[ADARB2-VIP-DACH2] | 181 |
| In8:[LHX6-SST-SEL1L3] | 119 |

Neurons: 237675 excitatory (Ex1 to Ex18) and 53655 inhibitory (In1 to In19) cells. Non-neuronal classes: Oligodendrocytes, Astrocytes, Endothelial, Microglia, OPC, Pericytes, Vascular, and 'unknown' (140,936 cells). **Microglia is labelled** (56,153 cells in `celltypes`).

Other label columns (counts):

- `layers1`: Oligodendrocytes 249283; Astrocytes 145011; unknown 140936; L2_3_IT 112930; Endothelial 79097; Microglia 56153; L5_IT 44679; OPC 30280; L4_IT 28717; Pericytes 26903; L6_IT 21296; Pvalb 20140; L6_CT 17363; Vascular 14001; Vip 11956; Sst 9758; L6_IT_car3 5323; Lamp5 5257; L6b 4201; L5_6_NP 2133; Lamp5_Lhx6 1717; Sst_Chodl 1666; Chandelier 1582; L5_ET 1033; Pax6 822; Sncg 757
- `custom_major_celltype_prediction`: Exc_Neurons 289874; Oligodendrocytes 258978; Astrocytes 209970; Endothelial 103918; Inh_Neurons 59814; Microglia 44581; Pericytes 34629; OPC 31230
- `major_celltypes_leiden`: Oligodendrocytes 289217; Exc_Neurons 258028; Oligo_Microglia 90845; Inh_Neurons 75749; Endothelial 71484; Astrocytes 52044; Microglia 49987; Pericytes 49608; Excitatory_mixed 37201; OPC 36361; Ast_oligo 12454; oligo_endothelial 6591; Oligo_microglia 3425
- `major_celltypes_ingest`: Exc_Neurons 312588; Oligodendrocytes 253260; Astrocytes 143550; Vascular 107377; unknown 78107; Microglia 55214; Inh_Neurons 54317; OPC 28581
- `major_celltypes_DNN`: Oligodendrocytes 237377; Exc_Neurons 230266; Astrocytes 139513; Microglia 137630; Endothelial 80342; unknown 78107; Inh_Neurons 55214; Vascular 44342; OPC 30203
- `ensemble_label`: Exc_Neurons 292388; Oligodendrocytes 250890; Astrocytes 167474; Endothelial 83846; Inh_Neurons 59453; Microglia 57174; unknown 49557; OPC 30594; Pericytes 27405; Vascular 14001; Excitatory_mixed 149; Ast_oligo 55; Oligo_Microglia 8

## Panel overlap with the Allen reference (markers derived from trimmed_means.csv, sha256 e6355e0e...; same code as scripts/gene_sets_reference.py via scripts/gene_sets_confirmatory_zenodo16703438.py)

- Panel 366 genes, 366 present in the Allen table (0 excluded; any panel gene absent from the Allen table would be excluded).
- Rule A (max neuronal-subclass mean minus max non-neuronal mean >= 1.0 log2): focal 183, other 83, neither 100.
- Rule B (top 10 per type, opposite-side contrast): focal 68, other 53, neither 245; 0 genes in both lists.
- Stop rule (fewer than 15 genes on either side under A or B): NOT triggered (smallest side 53). Phase B proceeds.

Gene sets: results/gene_sets_confirmatory_zenodo16703438.csv. Reference-table intersection with the 140-gene SEA-AD cortex panel not recomputed (not needed).

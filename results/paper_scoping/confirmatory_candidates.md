# Confirmatory test of the cortex result: candidate data (scoping only; nothing run or downloaded)

Cortex result = sherlock-spatial cortex follow-up on SEA-AD MTG (27 donors, neurons focal, lowfrac controls, 140 genes, additive / +squares / +pairs, LODO): results/followup/decision_cortex.md. That result was already seen and the 20-of-27 threshold was set after seeing 23 of 27, so it is not itself confirmatory. "Independent" below = data no one on this project has analysed.
Verified = read on a fetched page or bucket listing on 2026-12-18. Everything else is marked unverified.

## (a) Allen ABC atlas mouse MERFISH, already used in the 4480 repo

What exactly (local files, read-only): niche-project/external/brain/ (207 MB) with data/ (113 MB): brain4_cells.csv 28 MB (128,459 cells), brain4_counts.npz 25 MB, genes.csv (1,122 genes), selection.json, brain_label_mapping.csv, brain_section_info.csv; fetch_brain.py downloaded the raw h5ad per animal (Zhuang-ABCA-1 raw h5ad 1,193 MB per fetch.log), kept only 4 sections, and the big files were not kept.
- Source: Allen Brain Cell atlas, Zhuang-ABCA-1..4 (Zhuang lab MERFISH), 1,122 genes, one adult mouse each: ABCA-1 147 coronal sections (4.2M cells, 2.8M passing), ABCA-2 66 coronal (1.9M), ABCA-3 23 sagittal (2.1M), ABCA-4 3 sagittal (0.22M). Verified: https://alleninstitute.github.io/abc_atlas_access/descriptions/Zhuang_dataset.html . Data bucket used by 4480: https://allen-brain-cell-atlas.s3.us-west-2.amazonaws.com . Licence: not stated on that page (Allen Terms of Use presumably; unverified).
- Used by 4480: 2 animals (ABCA-1, ABCA-2), 4 coronal sections (1.078, 1.092, 2.036, 2.044; 29,605 to 34,735 cells each), 1,122 genes, taxonomy labels transferred (class/subclass/supertype); neuron labels exist (Glut, GABA classes; 10 coarse types in brain_label_mapping.csv). Source: external/brain/brain_section_info.csv, external/EXTERNAL_REPORT.md.
- NOT untouched. 4480 analyses on it (external/EXTERNAL_REPORT.md, results_brain_*.csv, ring_js_*.csv, comparability_per_slide.csv): neighbor-composition prediction with the DM head plus MLP, multinomial, Tangram-style, ridge, kNN, floor and ENVI baselines; within-section and leave-one-animal-out; split-half ceiling; oracle annulus/ring context; 28-class-label target; ring-distribution JS divergence; a second focal class = 007 L2/3 IT Glut neurons (ceiling only 0.09, fractions uninterpretable). Focal class was microglia.
- Same analysis as the cortex F suite (neurons focal, lowfrac controls, all panel genes, additive/+squares/+pairs on expression, leave-one-sample-out): NOT run on it, as far as I can find (grep of the 4480 repo found no such run; owner should confirm). But the data and the composition-prediction task were seen, and the mouse brain was used there as a "control, stereotyped anatomy" where the GBM pattern failed. Untouched animals: ABCA-3 and ABCA-4 (sagittal, 2 more mice) were not used by 4480. Their raw sizes: unverified (ABCA-1 raw h5ad was 1.19 GB).
- Donor structure: 2 animals analysed; 4 exist in total. Leave-one-animal-out with 4 animals: a "3 of 4" analogue of the two-thirds rule is very weak (one animal flips it). Also, sections within an animal are not independent.

## (b) Other human cortex datasets (ranked)

| Rank | Dataset | Platform / panel | Donors, sections, cells | Neuron labels | Access, size, licence | LODO >= 6 donors? |
|---|---|---|---|---|---|---|
| 1 | Huntington disease cortex MERFISH, Arnold-Garcia et al., Dryad doi:10.5061/dryad.fj6q57485; paper Cell, doi 10.1016/j.cell.2026.09.064 (per Dryad page) | MERFISH; 1,128-gene panel (adata_AGG_CAG.h5ad) and 188-gene panel (adata_short_all.h5ad) | 1,128-gene file: 4 controls + 5 HD; 188-gene file: 6 controls + 8 HD (428,973 cells); 185,721 cells in the 1,128 file; sections not stated | cluster_general and cluster_names per cell; whether a neuron class exists: unverified | Dryad; h5ad 1.80 GB, 1.43 GB, 0.30 GB; plus 9 single-molecule parquet 2.35 to 8 GB (total 49.4 GB); licence not named ("licensed for reuse"); login need unverified. https://datadryad.org/dataset/doi:10.5061/dryad.fj6q57485 | 188-gene file: yes (14 donors) but disease donors mixed; 1,128-gene file: 9 donors. Cortical region: unverified |
| 2 | SEA-AD other regions: medial entorhinal cortex, hippocampus (same bucket) | MERSCOPE (panel unverified; MTG is 140 genes) | Same SEA-AD donor pool (donor overlap with MTG: unverified). MEC combined h5ad 75.9 MB; hippocampus 107.7 MB | mapped labels in "_mapped.h5ad" (unverified) | Open, no account, Allen Terms of Use; bucket https://sea-ad-spatial-transcriptomics.s3.amazonaws.com/ (listing verified) | donor count unverified; same donors as MTG likely, so not donor-independent; MEC/HPF not neocortex |
| 3 | LIBD DLPFC schizophrenia Xenium, GEO GSE307404, Zenodo 10.5281/zenodo.19135970 | Xenium; panel unverified | Visium arm has 31 control + 32 SCZ donors; Xenium donor/section/cell numbers: unverified | unverified | GEO + Zenodo + Globus; code zip 45.3 MB CC BY 4.0; data size unverified. https://research.libd.org/spatialDLPFC_SCZ | unverified; potentially large donor count; check the Xenium subset |
| 4 | BRAIN Initiative cortex MERFISH, Brain Image Library doi 10.35077/g.1195 | MERSCOPE Ultra, pan-cortex panel (size unverified) | 4 donors (search snippet only) | designed to annotate major cortical cell types | page unreachable from here (connection refused); notice said repository under review | no (4 donors) |
| 5 | Fang et al. 2022 Science MTG/STG MERFISH, Dryad doi:10.5061/dryad.x3ffbg7mw | MERFISH 4,000 and 250 genes | 4 human donors (2 MTG, 2 STG), 1 to 3 replicates each | in the paper (125 populations); in files unverified (barcodes/features/matrix + sample_metadata.csv only) | 13.21 GB incl. mouse; Dryad login required; licence not named | no (4 donors) |
| 6 | 10x / HuBMAP / Vizgen public cortex sections | various | mostly 1 donor | n/a | not searched in depth; no multi-donor cortex found | no |

Also in the SEA-AD bucket (verified listing, see allen_email_draft.md): 28 donor prefixes for MTG; caudate_nucleus h5ad is a Xenium file (CaH_Xenium.2026-01-07.h5ad, 3.13 GB), not cortex.

## Which is independent of what has been seen
- None of the human options is both open, cortical, >= 6 donors, and verified with neuron labels.
- Best on paper: rank 1 (HD cortex, 188-gene file, 14 donors). Independent of SEA-AD cells and donors, same platform family (MERFISH), human cortex. Cost: disease cohort (8 HD vs 6 control) so donor effect confounded with disease; run controls-only (6) or HD-only (8) as separate legs; gene panel differs (188 vs 140) so the gene-set arms (focal 91 / other 24) do not transfer; neuron label and cortical region need checking first.
- Rank 3 (LIBD) could be best if the Xenium arm has >= 6 donors with neuron labels; needs one page read (GEO GSE307404 was blocked by a captcha here).
- Mouse ABCA-3/4: independent animals but only 2, and mouse; not a test of the human cortex result.
- Re-analysing 4480 mouse ABCA-1/2: not independent (data seen; 2 animals).

## Judgment calls (for the owner / Lingting; not decided)
1. Is a mouse test acceptable as "confirmation" of a human cortex result, or only as a generality check?
2. With 2 to 4 animals, the preregistered "20 of 27 donors" rule has no analogue; what is the success criterion (sign of mean gain, per-section count, a pooled test)?
3. Disease cohorts: include HD donors, or controls only (6 donors, just enough for LODO)?
4. Different gene panel (188 or 1,128 vs 140): is the confirmatory claim "same direction of the gain after squares" with a new gene-set definition?
5. Neurons focal needs a class that is well populated and not near-uniform (4480 found L2/3 IT ceiling 0.09 in mouse): acceptable to pick the largest neuron class per dataset?
6. Preregister before touching any candidate (as done for cortex, docs/PREREGISTRATION_CORTEX.md).

Unverified: neuron label presence in HD and LIBD files; HD region and licence; LIBD Xenium numbers; ABCA-3/4 file sizes and licence; BIL page; 4480 not having run an F-style analysis on brain (absence of evidence in a grep).

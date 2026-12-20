# Inspection: SIMVI melanoma CosMx (Zenodo 14708000), labels and metadata only

Date 2026-12-20. Melanoma_5612.h5ad, 478,277,043 B, md5 679da7c91a3563fc412eef5edbac851c (matches the Zenodo API), CC BY 4.0, stored in ~/Desktop/BMCS4480/sherlock-spatial-data/external/zenodo_14708000/ (not in the repo). Opened with scripts/inspect_h5ad_labels.py: obs and var only; X was never read; no model fit. Full obs summary: results/breadth_scoping/melanoma_obs_summary.txt; gene list: melanoma_genes.txt.

## Shape and fields
- 56,761 cells x 960 genes (no negative-probe names); obsm: spatial, X_pca, X_umap; no layers; uns has celltype_colors and CPID_str_colors.
- Units: 25 patients (`CPID_str`, 25 levels; `SPID` also 25), one TMA core each (`fov` 26 levels; `block` 16 levels). Cells per patient 951 to 6,040 (median 2,185). So there is no multi-section patient and no within-patient replicate. The Zenodo search summary "25 patients" is confirmed.
- Coordinates `obsm['spatial']`: CosMx global pixels, median nearest-neighbour distance per core about 47 px (range 38 to 64); microns need the vendor factor (0.18 um per px, to be confirmed). TMA extent about 24,000 x 52,000 px.
- Sample metadata (not used in any claim): SPEC_CATEGORY (MET 25,831 cells, cutaneous primary 16,785, node 9,600, mucosal primary 4,545), DX_STAGE (IB to IV), MUTATION (NONE, BRAF V600E/K, NRAS variants), TREATMENT (PEMBRO, IPI+NIVO, NIVO), Prior_Checkpoint_Blockade, and outcome fields (best response, PFS, OS, vital status). Outcome and `niche` (7 author niches) columns are not used.

## Cell types (`celltype`, 17 levels, the authors' labels; same vocabulary family as He 2022 NSCLC)
Tumor_b 15,080; Tumor_d 12,854; Tumor_c 8,096; Tumor_a 5,687; macrophage 3,101; Tumor_f 2,268; T CD8 memory 2,188; Tumor_e 1,904; fibroblast 1,488; endothelial 1,261; Treg 1,205; B-cell 1,129; plasmablast 180; pDC 167; NK 88; mast 52; T CD8 naive 13. Tumour = 6 clusters, 45,889 cells (81 percent); non-tumour 10,872 cells.
Patients with at least 100 / 200 cells: macrophage 11 / 6; T CD8 (memory + naive) 5 / 4 (2,201 cells); fibroblast 5 / 1; endothelial 4 / 0; Treg 3 / 1; B-cell 3 / 2; plasmablast, pDC, NK, mast: 0 or 1.

## Reference and focal candidates
Independent reference proposed and committed: Bruker CosMx-Cell-Profiles Human/SkinCancer_6k (1.6 MB profiles + 333 B cell counts; Bruker internal CosMx 6k skin-cancer FFPE; 18 types incl. Malignancy A/B; Bruker Non-Commercial license, license copy committed, data files fetched by scripts/breadth_fetch_reference.py and not committed; the experiment is "cancer/skin", not stated to be melanoma). Also IO_1k exists (pancreas and breast, no tumour type; not used). Panel overlap: 804 of 960 genes (84 percent).
Rule A focal markers (d >= 1) per candidate, on the 960 panel (melanoma_ref_marker_counts.csv): fibroblast 6, endothelial 2, mast 2, T CD8 1, all others 0; other side 60 to 93; rule B focal 10 each by construction. Eligibility scaled for a TMA (at least 2,000 focal cells, at least 5 patients with at least 100): macrophage and T CD8 only. Winner by the committed rule: T CD8 (1 marker, CCL5, versus 0 for macrophage). Stop rule: under 15 focal markers for every candidate, so melanoma direction B is all-genes only.
Direction A only? Not needed: an independent reference exists, but gene-set analyses are not possible (stop rule); all-genes direction B is possible.

## Caveats
Small cores (about 2,000 cells; only 10,872 non-tumour cells in all), focal T CD8 2,201 cells in 25 patients with 5 patients above 100. Expected to give wide, possibly undecidable claims.

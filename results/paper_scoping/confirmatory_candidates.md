# Confirmatory test of the cortex result: candidate data (scoping only; nothing run or downloaded)

Rule from owner: only datasets no one in either project (4480 or 4762/sherlock-spatial) has run; a two-thirds rule needs >= 6 held-out samples (donors/animals) with neuron labels. Checked 2026-12-18; "unverified" = not confirmed on a fetched page. Not-yet-run status: a grep of both repos found no mention of any dataset below (not an exhaustive proof).
Reference: cortex result = SEA-AD MTG, 27 donors, neurons focal, lowfrac, 140 genes, additive/+squares/+pairs, LODO (results/followup/decision_cortex.md).

## A. Qualifying (>= 6 samples), ranked

| Rank | Dataset | Platform / panel | Samples, sections, cells | Neuron labels | Accession / URL | Size; smallest download for expression + cell types + coordinates | Licence / access | Panel overlap with other tissues |
|---|---|---|---|---|---|---|---|---|
| 1 | Huntington disease frontal cortex MERFISH, Arnold-Garcia et al. (Cell 2026 per Dryad, doi 10.1016/j.cell.2026.09.064; preprint https://www.biorxiv.org/content/10.64898/2025.12.26.696622) | MERFISH; 188-gene panel (expanded cohort) and 1,128-gene panel (multimodal subset) | 188-gene file: 6 control + 8 HD donors, 428,973 cells; 1,128-gene file: 4 control + 5 HD donors, 185,721 cells; sections not stated | cluster_general and cluster_names per cell; preprint names excitatory L5-6 NP and L6b and inhibitory chandelier/SST types (28 clusters per a news summary, unverified); exact neuron class labels unverified until the h5ad is opened | https://datadryad.org/dataset/doi:10.5061/dryad.fj6q57485 | adata_short_all.h5ad 1.43 GB (smallest that satisfies >= 6 donors; includes expression, labels, coordinates per Dryad abstract); adata_AGG_CAG.h5ad 1.80 GB; single-molecule parquet 2.35 to 8 GB each (not needed). Both > 1.8 GB free? 1.43 GB fits barely | CC0 1.0 (verified on Dryad API record); Dryad login for download: unverified | 188 genes: overlap with SEA-AD 140 and the GBM 348 panels not computed (unverified). Region: "frontal cortex" per preprint search summary (unverified on the page itself) |
| 2 | LIBD DLPFC schizophrenia Xenium, GEO GSE307404 (Zenodo code 10.5281/zenodo.19135970; https://research.libd.org/spatialDLPFC_SCZ) | Xenium; panel size unverified | 24 donors / 24 samples (GSM9223468 onward; donor IDs Br1113, Br1139, Br2039, Br2421, Br2719, Br5314, Br5373, Br5400, Br5436, Br5588, Br5590, Br5622, Br5639, Br5746, Br5931, Br5973, Br6032, Br6389, Br6432, Br6437, Br6496, Br8433, Br8667, Br8772) from filelist https://ftp.ncbi.nlm.nih.gov/geo/series/GSE307nnn/GSE307404/suppl/filelist.txt; case/control per sample unverified (Visium arm 31 control + 32 SCZ); cells per section unverified (cell matrices 4.4 to 9.1 MB each) | NOT in the GEO files: the repo has processed-data folders 04_label_transfer and 06_cell_type_clustering, so labels are made by label transfer; whether labelled objects are released (Globus R objects?) unverified. Neuron classes unverified | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE307404 (captcha); data at the GEO FTP above | Only one downloadable object: GSE307404_RAW.tar 231,312,865,280 B (231 GB). Inside it per sample: cell_feature_matrix.h5 (0.16 GB for all 24), cells.parquet.gz (0.03 GB all 24), nucleus_boundaries.csv.gz (0.33 GB all 24), cell_boundaries 0.36 GB, transcripts.zarr.zip 46.4 GB all 24 (1.0 to 2.6 GB each), morphology 184 GB. Smallest set: h5 + parquet ~0.19 GB for all 24 (needs HTTP range reads into the uncompressed tar; untested) + labels from the authors/Globus (unverified) or our own label transfer | GEO public; no licence stated; code CC BY 4.0 | panel unverified |
| 3 | Human fetal cortex MERFISH, "Spatial transcriptomics reveals human cortical layer and area specification" (Nature 2025, https://www.nature.com/articles/s41586-025-09010-1) | MERFISH; panel not stated on Zenodo | ~10 specimen IDs (FB080, FB121, FB123, UMB1031, UMB1117, UMB1367, UMB1759, UMB5859, UMB5900, UMB5958; inferred from file names), ~45 section zips, > 18M cells; 4 time points, second and third trimester | excitatory neuron subtypes described in abstract; labels in files unverified | https://zenodo.org/records/15127709 | 45 zips, 69.1 GB total; 0.27 to 3.5 GB each (UMB5859_BA17 0.27 GB smallest; 6+ distinct specimens needs >= 6 zips, roughly 3 to 10 GB; contents of a zip unverified) | CC BY 4.0, open | panel unverified; fetal, not adult |

Caveats on ranking: 1 is the only one with confirmed small file size, CC0 and cell labels in the file; 2 has the most donors but labels and panel unverified; 3 is open and has >= 6 specimens but is fetal.

## B. Do not qualify (< 6 samples, or not cortex, or not usable)
| Dataset | Samples | Why | URL |
|---|---|---|---|
| Fang 2022 MTG/STG MERFISH (4,000 / 250 genes) | 4 donors | < 6; Dryad login required, no licence named; no label file seen | https://datadryad.org/dataset/doi:10.5061/dryad.x3ffbg7mw |
| BRAIN Initiative cortex MERFISH, Brain Image Library | 4 donors (search snippet) | < 6; page unreachable (connection refused) | https://doi.brainimagelibrary.org/doi/10.35077/g.1195 |
| Human basal ganglia MERFISH, Dryad gxd25483c | 3 to 4 donors (6 MERFISH sections), 9.35 GB | < 6; not cortex; login | https://datadryad.org/dataset/doi:10.5061/dryad.gxd25483c |
| SEA-AD medial entorhinal cortex / hippocampus (same bucket) | donor count unverified (one combined h5ad each: MEC 75.9 MB, HPF 107.7 MB) | same SEA-AD donor pool as MTG (overlap unverified), allocortex; whether either project ran them: no trace found. Could qualify if >= 6 donors with neuron labels; open h5ad needed | https://sea-ad-spatial-transcriptomics.s3.amazonaws.com/ |
| SEA-AD caudate Xenium (CaH_Xenium.2026-01-07.h5ad, 3.13 GB) | unverified | not cortex | same bucket |
| 10x public Xenium / Vizgen sections | 1 donor each | < 6 | not searched exhaustively |
| HuBMAP | no multi-donor cortex found | search returned none | unverified |

## C. Excluded and why
- Allen ABC atlas mouse MERFISH, Zhuang-ABCA-1/2 (4480 repo external/brain: 2 animals, 4 sections, 1,122 genes): already analysed in 4480 (composition-prediction baselines, ceilings, ring context, LOSO, a second neuron focal class). Not confirmatory.
- Zhuang-ABCA-3/4 (2 more mice, sagittal): unseen, but only 2 animals (< 6) and the same atlas.
- SEA-AD MTG: the discovery set itself.

## D. Questions for owner / Lingting (not decided)
1. Which of these counts as "same biology": disease cohort (HD vs control) and fetal tissue differ from aged MTG; use controls only (HD file: 6 controls) or all donors?
2. Panel difference (188 or 1,128 vs 140): what is the confirmatory statement, given the focal 91 / other 24 gene sets do not transfer?
3. LIBD: is a self-run label transfer acceptable if released labels do not exist? SCZ vs control mix.
4. Preregister the rule and the neuron class (largest present in all donors) before opening any file.
5. Is a 1.4 GB file on the 1.8 GB disk acceptable, or use the external drive?

## E. Still unverified
Neuron label names in HD and LIBD files; HD cortical region on the page itself; LIBD panel, cells, case/control, label release; fetal panel and zip contents; MEC/HPF donor counts and labels; panel overlaps; Dryad download login for HD; the Cell publication status of the HD paper. Pages that blocked: GEO acc.cgi (captcha), BIL (refused), GitHub README (404).

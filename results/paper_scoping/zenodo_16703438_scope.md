# Scope: Zenodo 16703438 (Xenium human brain, AD vs control, BA9 and BA17)

Metadata only (REST API JSON + Xenium_Metadata.xlsx, 77 KB). No data files downloaded. Not listed in confirmatory_candidates.md; not previously analysed by owner projects.

## Record
| Field | Value |
|---|---|
| Title | Molecular Signatures of Resilience to Alzheimer's Disease in Neocortical Layer 4 Neurons |
| Authors | Cobos, Inma; S Akila Parvathy Dharshini; Sanz Ros, Jorge (Stanford) |
| DOI | 10.1101/2024.11.03.621787 (bioRxiv; Zenodo-minted DOI not in API field) |
| License | CC BY 4.0, open access |
| Published | 2025-08-01 |
| Complete bundles | Stanford Digital Repository https://purl.stanford.edu/vg298zy4449 (morphology.ome.tif, full Xenium Ranger bundles) |

## Files (bytes, md5)
| File | Bytes | md5 |
|---|---|---|
| processed_xenium_slides.h5ad | 2,190,647,732 | 8f96dcd7211d073e60998a4170c36a8e |
| slide_1_celltypes.csv | 7,341,739 | 5f852996c4b5c802eff6d55720829b71 |
| slide_2_celltypes.csv | 6,058,242 | 1bc11fd51e18a6d14f960bcca810be61 |
| slide_3_celltypes.csv | 6,824,402 | c75a615eea372b30fb532b945b3d4ed0 |
| slide_4_celltypes.csv | 7,139,451 | 8c419cd7d9105605dfb61e9f50a440fd |
| slide_1_layers.csv | 6,079,620 | 729e1e9e6149fbfda8ba13ae5a6865ea |
| slide_2_layers.csv | 4,992,404 | f23f792efd401dc4f2aa4c61b7fae3e7 |
| slide_3_layers.csv | 5,358,743 | 54562203c1b0fa5b1fb1e88ca6bfe5d8 |
| slide_4_layers.csv | 5,893,967 | a72fe33d86c7909110b1f1b7eabd5f7f |
| Xenium_Metadata.xlsx | 77,020 | f15cbb1220d58149e0bed46f7170f904 |
| Xenium Explorer user guide .pdf | 116,738 | 7dcee7fff9dfba61e5f3d2ad310cb1ca |
| slide_1_20250321_191711.tar.gz | 15,916,679,168 | 05586ee5861e6db034a344307880c71a |
| slide_2_20250321__191712.tar.gz | 20,740,390,912 | 7d79fc680941caee79eb5ac35361b397 |
| slide_3_20250321__191339.tar.gz | 20,985,593,856 | 5bf32a6f04489425e56390da627b0779 |
| slide_4_20250321__191340.tar.gz | 21,121,171,456 | ba29ff214b7d1d42b4f64a9418aa6f73 |


## 1. What the files are
- 4 Xenium slides, each = 4 sections (2 donors x BA9 + BA17). Per-slide raw Xenium Ranger tarballs 15.9 to 21.1 GB (total 78.8 GB): NOT needed.
- processed_xenium_slides.h5ad (2.19 GB): processed AnnData for all slides (expected counts + labels + spatial coords; contents NOT verified, not opened). Fits in 5 GB.
- Per-slide celltypes.csv and layers.csv (~5 to 7 MB each): per-cell label tables (columns unverified; likely cell_id + label / layer).
- Minimal set: processed_xenium_slides.h5ad alone = 2,190,647,732 B (2.19 GB). Optional add: xlsx 77 KB. If the h5ad lacks labels or xy, add the 4 celltypes CSVs = 27.4 MB: total ~2.22 GB. Disk is 4 GB free: tight; stream or download to external disk.

## 2. Cell-type labels (from description; field names unverified until h5ad is opened)
- Labels present: neuronal subtypes plus cell types, produced by 4 methods: manual curation (kNN, Leiden, markers), heuristic top-transcript script, spatialID DNN trained on SEA-AD DLPFC, ingest label transfer from authors' snRNA-seq (BA9, BA17).
- Neurons labelled with subtypes (study is about layer 4 excitatory neurons; SEA-AD taxonomy implies excitatory layer classes and inhibitory subclasses): likely yes, exact classes unverified.
- Non-neuronal (astro, oligo, OPC, microglia, endothelial): not stated in description; SEA-AD-trained spatialID implies yes. Microglia as labelled class: probable, UNVERIFIED. Resolution (class/subclass) and obs column name UNVERIFIED.

## 3. Coordinates and panel
- Per-cell x/y: Xenium standard (microns); stored in h5ad obsm spatial or cells.csv: unverified.
- Panel: 266-gene predesigned Xenium Human Brain panel + custom 100-gene panel (xlsx lists 99 non-empty gene names in 'Gene panel' sheet; description says 100) = ~365 genes. Same panel across all sections (4 slides run with same design, per description).
- Custom 100-gene list: Xenium_Metadata.xlsx sheet 'Gene panel' (77 KB, fetched). The 266 predesigned gene list is on the 10x site (not fetched).

## 4. Donors (xlsx 'Tissue' sheet; each donor has BA9 and BA17 = 16 sections)
| Donor | Slide | Age/Sex | Group | Braak/CERAD/Thal | APOE | PMI h |
|---|---|---|---|---|---|---|
| 302 | slide 4 | 73 M | Control | III / C0 / 1 (ADNC A1B2C0) | e2/e3 | 18 |
| 304 | slide 1 | 78 M | Control | III / C0 / 0 | NA | 11 |
| 85 | slide 2 | 58 M | Control | 0 / C0 / 0 | NA | 12 |
| 90 | slide 3 | 59 F | Control | 0 / C0 / 0 | NA | 21 |
| 98 | slide 1 | 75 F | AD | VI / C3 / 4-5 | NA | 9 |
| 99 | slide 4 | 74 F | AD | VI / C3 / 4-5 | NA | 12 |
| 192 | slide 2 | 63 M | AD | VI / C2 / 5 | e3/e3 | 14 |
| 194 | slide 3 | 66 M | AD | VI / C3 / 4 | e3/e4 | 19 |

Split: 4 control, 4 AD; 2 sections per donor (BA9, BA17): 8 BA9 + 8 BA17. Each slide = 1 control + 1 AD donor x 2 regions = 4 sections, so slide is balanced against disease (little slide/disease confound). Caveat: controls 302 and 304 have Braak III and A1/A0 B2 (intermediate NFT), so "control" is not pathology-free. "Control primary" = 4 donors (8 sections); all 8 as stratified secondary is feasible.

## 5. License and prior use
CC BY 4.0. No prior use by owner projects (GBM Xenium SNU18/21/25/33, SEA-AD MERFISH, mouse ABCA, breast, NSCLC); not in confirmatory_candidates.md.

## Panel overlap with SEA-AD 140 (results/gene_sets_reference.csv, tissue=cortex)
- Custom 100 panel overlap with 140 cortex genes: 8 (NDNF, SCUBE1, FEZF2, NPY, CARTPT, SV2C, SMYD1, TLL1). (Custom panel vs the 477-gene union incl. GBM: 18.)
- The 266 predesigned brain panel list is not obtained; it likely holds many canonical markers (CUX2, RORB, SLC17A7, GAD1 etc.), so true overlap is probably much higher; verify by reading var_names of the h5ad (cheap once downloaded).
- 'Neurons focal' model: rules A (threshold) and B (rank) were defined on the SEA-AD 140 panel. A new panel needs: (a) intersection of reference genes with var_names, rules re-evaluated on the intersection (A/B membership recomputed from the SEA-AD trimmed means restricted to shared genes); (b) a focal-type reference (here SEA-AD DLPFC, which the authors' own labels are trained on: circularity caveat); (c) per-section gene-count floor and coverage report. Run feasibility depends on overlap; cannot confirm without the full gene list.

## Unverified items (need h5ad open or 10x panel list)
obs column names/resolution, microglia class presence, coordinate field, total cell count, 266-gene list.

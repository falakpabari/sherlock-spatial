# Breadth suite: scoping (no model run, no VM, no large download)

Date 2026-12-20. Metadata, headers, API JSON and small tables only (total fetched under 10 MB). Nothing downloaded to the data folders. "unverified" = not confirmed on a fetched file or page. Companion tables in this folder: `dataset_availability.csv`, `nsclc_reference_options.csv`, `pipeline_inventory.csv`, `candidates.csv`.

## 1. Data: where it is now, what to (re)download

Laptop: 5.7 GB free of 460 GB (99% full), 16 GB RAM. VM falak-pabari-cll-cpu: 32 vCPU, 67 GB RAM, about 36-44 GB free disk (figures from the brief; VM TERMINATED and not touched; its current data contents are unknown).

| dataset | on the laptop now | to (re)download | files over 2 GB |
|---|---|---|---|
| SEA-AD MTG MERFISH (27 donors, 69 sections, 140 genes) | `niche-project-wt/notebook_data/seaad/data/SEAAD_MTG_MERFISH.2024-12-11.h5ad` 497,737,587 B (HEAD on the S3 URL gives the same size); neurons cache `sections_neurons.pkl` 479 MB; Allen `trimmed_means.csv` 24 MB at `sherlock-spatial-data/external/allen_seaad/` | nothing | none |
| Zenodo 16703438 Xenium (8 donors, BA9/BA17, 366 genes) | `sherlock-spatial-data/external/zenodo_16703438/`: `processed_xenium_slides.h5ad` 2,190,647,732 B, `prepared_neurons.npz` 452 MB, four `slide_N_celltypes.csv` 27 MB, `Xenium_Metadata.xlsx` | nothing | the h5ad is 2.19 GB (already local). The four raw slide bundles (15.9, 20.7, 21.0, 21.1 GB) are NOT needed |
| CosMx NSCLC, He 2022 (8 slides, 5 patients, 960 genes) | nothing: no counts, no Giotto object, no compact arrays anywhere under ~/Desktop/BMCS4480 (only result tables and notebooks) | 8 per-slide `SMI Flat data.tar.gz` + `All SMI Giotto object.tar.gz` from `s3://nanostring-public-share/SMI-Compressed/` (HTTPS listing, no aws cli): Lung5_Rep1 1.574, Lung5_Rep2 1.632, Lung5_Rep3 1.411, Lung6 1.524, Lung9_Rep1 1.079, Lung9_Rep2 1.770, Lung12 1.180, Lung13 1.144, Giotto 0.930 = **12.24 GB total** | no single needed file is over 2 GB (largest 1.77 GB). The **total (12.2 GB) is over 2 GB: owner approval needed**. Never needed: `All SMI Flat data.tar.gz` 11.3 GB, `All SMI RawMorphologyImages` 361 GB, `All SMI data` 374 GB, per-slide RawMorphologyImages 25-104 GB each |

Notes
- Source of the NSCLC list: niche-project `docs/DATA.md`, `scripts/download.sh` group `lung` (fetches exactly these nine files; it refuses single files over 5 GB). `prepare_external.py` steps `lung_labels` (needs R with data.table) and `lung_compact` build `notebook_data/nsclc/data/<slide>/{counts.npz,obs.csv,genes.csv}`; 960 genes, negative and control probes dropped.
- NSCLC on the laptop: download-extract-compact-delete one slide at a time would fit 5.7 GB only barely (the flat files extract to several GB each); recommend the VM (12.2 GB raw fits in 36-44 GB; compact output is small). Needs owner schedule (VM hands-off rule).
- SEA-AD and Zenodo: can run on the laptop (data local). Zenodo h5ad loading on 16 GB RAM is the tight point; `prepared_neurons.npz` avoids it.
- Already local, no new download needed for the two cortex sets: both reference gene-set files are committed on `paper` (`results/gene_sets_reference.csv`, `results/gene_sets_confirmatory_zenodo16703438.csv`).

## 2. Marker rule A reference per panel

- SEA-AD and Zenodo cortex: reuse the committed Allen `trimmed_means.csv` rule-A sets as they are (sha256 e6355e0ed385...; SEA-AD 140 genes; Zenodo 366 genes, 183 focal / 83 other / 100 neither).
- CosMx NSCLC (960 genes): a lung reference independent of the He 2022 expression is needed. The 4480 predictability diagnostic used a data-driven rule on the dataset itself, so it cannot be reused for a rule that must be independent.

Options (details and caveats in `nsclc_reference_options.csv`):

| option | what it is | size | per-type table without downloading an atlas | licence |
|---|---|---|---|---|
| **1 (recommended). Bruker CosMx-Cell-Profiles, `Human/LungCancer_6k`** | per-type mean profile from an independent CosMx 6k lung-cancer FFPE experiment (Bruker internal, not He 2022); 19 types: Malignancy, Epithelial, Fibroblast, Endothelial A/B, Lung cell, B cell, Plasma, Plasmablast, T CD4, T CD8, Treg, NK, Neutrophil, Monocyte, Macrophage, Myeloid, cDC, pDC; 130,123 cells; 5,742 targets | profiles.csv 1.9 MB (+ target.averages 2.1 MB, stddevs 2.0 MB) | yes, committed CSV on GitHub | GitHub licence = NOASSERTION; read the 6.6 KB LICENSE before committing the table |
| 2. Travaglini 2020 HLCA (CELLxGENE collection 5d445965) | normal lung scRNA, 10x 65,662 cells (0.60 GB) + Smart-seq2 9,409 (0.19 GB) | 0.79 GB | per-type profile also published as `Lung_HCA.RData` (3.0 MB) in Bruker CellProfileLibrary; or the WMG API | CC BY 4.0 expected (collection field empty in API) |
| 3. CELLxGENE WMG API v2 (POST `api.cellxgene.cziscience.com/wmg/v2/query`) | precomputed per gene x cell type mean-of-expressing (`me`), fraction expressing (`pc`), cell count; tested live: 2 genes = 1.5 MB (all tissues), 2 s | about 0.75 MB per gene unfiltered (960 genes ~0.7 GB; filter to one dataset id to cut it) | yes, no atlas download; mean over all cells = me x pc; not a trimmed mean; natural log scale | CC BY 4.0 |
| 4. Bruker CellProfileLibrary lung RData (Lung_HCA 3.0 MB; Adams Control/COPD/IPF 5.4-5.7 MB) | published scRNA per-type profiles; needs R/pyreadr | 3-6 MB | yes | NOASSERTION |
| 5. HLCA Sikkema 2023 (collection 6f6d381a) | full 2,282,447 cells 21.9 GB; core 584,944 cells 5.87 GB | over 2 GB | no per-type table found; use option 3 instead | verify |
| 6. NSCLC scRNA (Salcher 2022, Lambrechts 2018, Kim 2020, Maynard 2020, Zilionis 2019) | tumour-aware | not sized in this scoping | not verified | not verified |

Why option 1: same platform and probe chemistry, has a tumour class (the He tumour clusters have no counterpart in normal-lung atlases), tiny, committed per-type table. Caveats: (i) values are InSituType net profiles (negative-probe subtracted mean counts per cell), not log trimmed means, so the "1.0 log2" threshold must be restated on log2(1 + profile) or as a fold ratio and fixed before any look; (ii) the vendor removed genes with high CosMx/scRNA discordance; (iii) labels are vendor-assigned; (iv) panel overlap with the 960 He genes is NOT computed (the 960 list is only in the flat files; a 6k panel is expected to contain most, unverified). Fallback if overlap is poor: option 3 or 2.

Panel genes available per reference: not computable here (needs the 960 gene list, which sits inside the 1-2 GB flat files). First run-time step: read the gene header of one flat file (a few MB after partial extract) and intersect; record the overlap count per reference before choosing.

NSCLC He 2022 labels (author labels from the Giotto object, as used by niche-project `load_nsclc` / `nsclc_label_mapping.csv`): B-cell, plasmablast, NK, T CD4 naive/memory, T CD8 naive/memory, Treg, endothelial, epithelial, fibroblast, mDC, macrophage, monocyte, pDC, neutrophil, mast, and tumor 5 / 6 / 9 / 12 / 13 (patient-specific tumour clusters), plus unlabelled (about 5% of cells). Cells per slide (niche-project `nsclc_section_info.csv`): Lung5_Rep1 100,292; Rep2 106,660; Rep3 100,264; Lung6 93,795; Lung9_Rep1 91,972; Lung9_Rep2 150,504; Lung12 73,997; Lung13 not read (about 70k; unverified). Focal (myeloid) counts per slide: 16,340; 15,151; 16,510; 8,554; 7,841; 3,431; 2,622 (Lung13 not read). **Per-type cell counts for other types are not available without the Giotto object (0.93 GB); reading them is the first step after approval.**

Proposed pre-stated focal-type rule (not decided here; "to be decided by the rule at run time"):
1. Reference = option 1 (fixed, hash recorded). Candidate focal types = the author fine labels present in at least 5 patients, mapped to the reference type (map committed before run).
2. Rule A for type T: a panel gene is a T-marker if (reference mean of T) minus (max reference mean over all other mapped types) >= 1.0 on log2(1 + CP10K-style scale of the profile); the threshold is stated on the reference scale and kept.
3. Eligibility: at least 5,000 focal cells and at least 5 patients with at least 200 focal cells each (note: the existing 8 slides cover 5 patients; Lung12 has only 2,622 myeloid cells in total, so type eligibility is expected to bind for rare types).
4. Pick the eligible type with the most rule-A markers; tie-break: more cells; further tie: alphabetical. Report the marker count and cell count per type for all types (the table is part of the pre-registration).
5. Unknown beforehand: tumour has no single reference counterpart per patient cluster; tumour clusters are patient-specific, so a tumour focal type is likely to fail the "at least 5 patients" clause by construction. Decide in the prereg whether tumour is excluded up front (recommended).

## 3. Pipeline entry points

Direction A (4480 niche-project, main; target = neighbour cell-type composition, DM head, score = R^2 / split-half Spearman-Brown ceiling). Full table in `pipeline_inventory.csv`.

| quantity | exists as code | results exist for |
|---|---|---|
| within-sample fraction of ceiling | yes: `niche/evaluate.py` `run_within`, `build_section`; `niche/model.py` `train_dm`; notebooks 02, 08 | GBM, NSCLC (myeloid focal), brain (microglia), breast, SEA-AD microglia (`seaad_table.csv`), SEA-AD neurons partial (`results/cortex_neurons/seaad_neurons_verdict_first5.csv`: 684,807 neurons, within all 27 donors 0.301) |
| leave-one-sample-out | yes: `run_loso`; notebooks 05, 08 | same; SEA-AD neurons LODO only 5 of 27 donors (0.181; loss 13.9 points) |
| oracle district context | yes: `niche/context.py` `rings()` (annulus 50-100 um excluding 1-hop and 2-hop Delaunay neighbours; ring 100-200 um), `build_section` stores `ctx`, `run_loso(..., use_ctx=True)` ("LOSO DM + oracle context"); notebook 06 G0 (leaked) and G0b | GBM (`context_oracle_table.csv`, `context_summary.csv`), NSCLC, brain, SEA-AD microglia (`seaad_table.csv`: oracle 0.749 vs LODO -0.104) |
| sparse-survey test, 10/3/1 percent | exists ONLY as inline notebook code: `notebooks/06_context.ipynb` part G0d (random fraction of all cells labelled; rings from labelled cells only; training patients get independent draws at the same rate; 5 draws = 5 fold repeats; 100% reference with the same annulus) | GBM only: `context_sparse_labels.csv`, `context_sparse_labels_table.csv` (e.g. 10%: 38/80/56/66% of ceiling for SNU18/21/25/33) |
| "context recovery" | not defined as one number in the repo | (see open questions) |

What must be run: SEA-AD neurons (all 27 donors LODO, oracle, sparse); Zenodo neurons (loader is new for 4480: `build_section` inputs from the h5ad, 8 donors, BA9+BA17 stacked as one donor); NSCLC on the focal type chosen by the rule (existing run is myeloid); the sparse test on all three (code must be ported out of the notebook into a function).

Direction B (4762 sherlock-spatial `paper`: ridge a/b/c, contrast r / sqrt ceiling):
- SEA-AD: `scripts/08_seaad.py` runs as is (`SEAAD_H5AD=...`, `--focal neurons`); shuffled-columns control built in; results under `results/cortex_exploratory` and `results/pooled_probation/stage_d`. Permuted-expression null for SEA-AD: `null_*` files exist in `cortex_exploratory` (check that they were run with the same design before reusing; otherwise rerun).
- Zenodo 16703438: done (`results/confirmatory/RESULT.md`, `scripts/confirmatory_zenodo16703438.py`): LODO gain +0.0036, shuffled +0.0001, permuted-expression null +0.0038 (equal to the real gain), within-donor gain negative in 8 of 8. Reuse as committed.
- NSCLC: needs a CosMx loader for the 4762 code (960 genes, label mapping, patient as held-out unit, focal type from the rule, panel gene set from the NSCLC reference). `07_interaction_genes.py` is SNU21-specific; interaction genes with base-rate enrichment exist for GBM and SEA-AD only and need a dataset-general version for Zenodo and NSCLC.
- Neither project has "pairs" or "squares" on NSCLC.

Compute estimates (my estimates from the run times in `docs/REPRODUCE.md` and the cell counts; not measured):

| dataset | direction A | direction B |
|---|---|---|
| SEA-AD neurons (684,807 focal cells) | laptop 8-16 h (per-cell ring loop in Python and DM fits on 700k cells), VM 2-4 h | laptop 0.5-2 h (08_seaad ran in minutes on microglia; neurons are 10x larger) |
| Zenodo neurons (983,730 cells, 8 donors) | laptop 6-12 h (RAM tight), VM 2-4 h | done; rerun not needed |
| NSCLC (about 0.79M cells, 5 patients) | VM 3-6 h plus download and compact 1-2 h; laptop not recommended (disk) | VM or laptop 1-3 h after compact; loader writing is the work |
| sparse test (10/3/1%) | multiply A by about 4 (three rates + 100% reference) unless rings are cached: VM | not applicable |

Needs the VM: NSCLC download and compact; sparse test on all three; the A direction on neurons. Everything else runs on the laptop.

## 4. Candidates for further public sets (list only; none run)

At least 5 samples and a labelled focal type; ranked by samples, then label quality, then smallest download (full columns in `candidates.csv`; "never analyzed" = no trace in either repo, not an exhaustive proof).

| rank | dataset | tissue / platform | samples | cells / panel | focal-type candidates | minimal download | licence | never analyzed |
|---|---|---|---|---|---|---|---|---|
| 1 | Vannan 2025 pulmonary fibrosis, GEO GSE250346 | lung, Xenium | 35 lungs / 45 samples | 1.6M cells, 343 genes | macrophage, AT2 etc; label file unverified | about 24 GB (node_meta 9.6 GB + transcripts 14.1 GB; labels in node_meta unverified); no needed file over 2 GB, total over 2 GB | GEO, not stated | yes |
| 2 | SIMVI melanoma, Zenodo 14708000 | melanoma, CosMx 1k | 25 patients per search summary (one TMA run; unit = core, unverified) | not stated | tumour / T / myeloid (unverified) | `Melanoma_5612.h5ad` 478 MB | CC BY 4.0 | yes for data (SIMVI only as a method on GBM) |
| 3 | LIBD DLPFC schizophrenia, GEO GSE307404 | cortex, Xenium | 24 donors | unverified | neurons by label transfer; released labels unverified | h5 0.16 GB + parquet 0.03 GB via range reads inside a 231 GB tar (untested) | GEO, not stated | yes |
| 4 | Huntington frontal cortex MERFISH, Dryad fj6q57485 | cortex, MERFISH | 14 donors (6 control + 8 HD) | 428,973 cells, 188 genes | neuron classes in the file (names unverified) | `adata_short_all.h5ad` 1.43 GB | CC0 | yes |
| 5 | Human fetal cortex MERFISH, Zenodo 15127709 | fetal cortex, MERFISH | about 10 specimens / 45 sections | over 18M cells | excitatory subtypes (unverified) | 6 section zips from distinct specimens about 3-10 GB (smallest 0.27 GB; three zips over 3 GB) | CC BY 4.0 | yes (fetal) |
| 6 | GBM-Space, BioStudies S-BIAD2898 | glioblastoma, Xenium | 8 tumours / 17 sections | 315 genes | myeloid (labels unverified) | per-section zarr zips, sizes not stated | not stated | partly (3-tumour pilot done; 5 tumours untouched) |
| 7 | Petti GBM Xenium, Zenodo 20709378 | glioblastoma, Xenium | 8 patients / 15 sections | 362 genes | broad myeloid | two .rds 6.04 + 4.49 GB (both over 2 GB) | CC BY 4.0 | yes, but not a new tissue |
| 8 | CRC Xenium + MERFISH, Zenodo 25424746 | colorectal, Xenium+MERFISH | 63 samples / 34 patients | unverified | unverified | files restricted (access_right restricted) | n/a | yes if access is granted |

Excluded: SEA-AD MEC/HPF (same donor pool as MTG, not independent), CosMx BCC Zenodo 14330691 (4 patients), single-patient 10x sets. Practical order if the owner wants cortex replication: 4 then 3. If a second tissue is wanted: 2 (smallest download) then 1 (largest cohort but about 24 GB and 343-gene panel).

## 5. Proposed outline of docs/PREREGISTRATION_BREADTH.md

Recommended defaults in brackets.

1. Purpose and the claim set (the four-part pattern: contact-scale signal within, district-scale loss across, additive within a few percent of the richest design, no transferable interaction), each stated as a testable criterion.
2. Datasets and units: SEA-AD (27 donors), Zenodo (8 donors, BA9+BA17 stacked as one donor), NSCLC (5 patients; slides of a patient held out together) [as in the owner's plan]; hash of every input file.
3. Focal types: neurons (Ex + In) for the two cortex sets [as run before]; NSCLC by the rule in section 2 above, reference hash recorded.
4. Marker rule A and reference per panel [Allen trimmed means for cortex; CosMx LungCancer_6k for NSCLC]; threshold scale; overlap count; panel gene sets committed before any run.
5. Ceiling and score definitions, one per direction (see conflict 2).
6. Direction A protocol: DM head, within-sample (block holdout), LOSO, oracle rings, sparse survey (10/3/1%, 5 draws), fixed hyperparameters.
7. Direction B protocol: a/b/c designs, lowfrac primary, alpha 1.0, per-fold within-sample score with pooled ceiling, LODO, gain after squares, interaction genes with base-rate enrichment.
8. Nulls: shuffled columns and permuted expression, definition of "the claim survives".
9. Per-tissue decision rule for "pattern holds" (numeric thresholds, see open questions).
10. Pre-existing knowledge disclosure (what was already seen on each dataset: SEA-AD and Zenodo B results, GBM, NSCLC myeloid; list per dataset).
11. Deviations policy, summary table and figure specification, commit-hash recording.

## 6. Conflicts with earlier decisions and open questions for the owner

Conflicts (flagged)
1. "Both nulls as criteria for every claim" vs earlier rules. The Zenodo confirmatory passed on its pre-registered rule (7 of 8 donors positive, net +0.0034) although the permuted-expression null gain (+0.0038) matched the real gain (+0.0036) and within-donor gains were negative in 8 of 8; the confirmatory RESULT.md itself says the rule "did not include that null". Making both nulls criteria for every claim therefore reverses the earlier Zenodo PASS; the owner should say that the new suite supersedes it and state the old result as "not distinguishable from null". The earlier within-donor adoption rule (null gain not positive beyond +0.005 and |null r| under 0.02) is a threshold, not an "equal to real" criterion: pick one (recommend: gain must exceed the null by more than the null's donor-sd, in at least 75% of units, and the threshold stated numerically).
2. "Square-root ceiling" is the 4762 ceiling (sqrt(2 rho / (1 + rho)), on a correlation). The 4480 direction-A score is R^2 divided by a split-half Spearman-Brown ceiling of the composition target, a different quantity and scale. A single "fraction of ceiling" column across both directions mixes two definitions; either keep both with distinct names or recompute A on the square-root ceiling.
3. "Within a few percent" for additive vs richest design: no number exists. Earlier thresholds in this project are in fraction-of-ceiling points (15 points for "holds" in SEA-AD, 0.005 for null adoption). Recommend: |(fraction of ceiling for squares+pairs) minus (additive)| at most 0.03 (3 points) on the mean, stated per dataset.
4. "Context recovery": not defined in the 4480 pipeline as one quantity. Recommend (oracle LOSO minus LOSO) / (within minus LOSO), per held-out unit, mean and range; for SEA-AD microglia it exceeds 100% (oracle 0.749 vs within 0.087), so cap or report raw difference too.
5. "Sparse survey at 10, 3 and 1 percent" is defined for GBM as a random fraction of ALL cells labelled, with the unseen patient's other cells unlabelled and training patients given independent draws. The same fraction means different cell counts per dataset (CosMx cells are larger and sparser than MERFISH/Xenium), and SEA-AD/Zenodo have two or more sections per donor. Recommend: same fraction of all cells, drawn per section, same annulus definitions in microns, 5 draws; report the absolute labelled cells per 100 um disc as well.

Open questions (defaults in brackets)
1. Leave-one-sample-out unit: donor for cortex (both sections of a donor out) and patient for NSCLC [yes]; Zenodo BA9 and BA17 of one donor together [yes].
2. Zenodo labels were partly transferred from a SEA-AD-trained classifier: accept for a breadth claim? [yes, disclosed]
3. SEA-AD focal: neurons only (the 4480 microglia run exists; neurons partial) [neurons only per the plan].
4. NSCLC: exclude tumour from the focal rule up front? [yes]; reference = option 1? [yes]; accept its licence NOASSERTION? [check LICENSE text first].
5. Approve the 12.2 GB NSCLC download and a VM session? [yes, after owner schedules the VM].
6. Which further set (if any) after approval: [rank 4 (HD cortex, 1.43 GB) for cortex or rank 2 (melanoma, 478 MB) for a second non-brain tissue]; need at least 5 units: all listed have 5 or more.
7. Panel mismatch across datasets (140, 366, 960 genes): the claim is per tissue, not pooled [yes]; gene sets differ by design.
8. Pass/fail numbers for "pattern holds per tissue": district-scale loss across = (within fraction minus LOSO fraction) at least 15 points [as SEA-AD prereg "holds" boundary]; contact-scale signal within = within fraction at least 0.5 of ceiling? Needs the owner's number (SEA-AD microglia within is 0.087 and neurons 0.30, so a 0.5 bar would fail cortex).
9. Both nulls' definition for direction A (A has no gain term): apply only to B, or add a shuffled-composition null for A [apply only to B and add a label-permuted null for A].
10. One summary figure: panels per tissue, or per quantity [per quantity with tissues as colours].
11. VM disk contents unknown to this scoping (not touched).

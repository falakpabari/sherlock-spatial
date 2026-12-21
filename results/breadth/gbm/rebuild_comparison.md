# GBM inputs: rebuild from the extracted Xenium sections vs the original 4480 files

Rebuilt on the VM (falak-pabari-cll-cpu, ~/ss_work/gbm_rebuild/patients) from /mnt/disks/gse311112/niche_transfer/data/extracted/{S1,S2,S5,S6,S34,SNU21,SNU33} and the authors' labels (source_data_files/xenium_4samples_meta.data.csv), with niche-project scripts/prepare_gbm.py (branch spatialkit-unify, unchanged; steps prepare, graphs, consensus_niches, noise_ceiling, export_patients, export_context_inputs) called from a scratch driver, plus the removed scripts src/40_export_unlabeled_counts.py (69be20f) and src/42_export_scale_graphs_patients.py (411769d) ported verbatim. Original = /mnt/disks/gse311112/niche_transfer/notebook_data/patients (read only).

Changes needed for the rebuild (the driver patches the imported module; prepare_gbm.py is not edited):

1. graphs: only the 4 graph settings that later steps read are built (delaunay_50, knn_10, radius_50 for the consensus composition; radius_75 for the noise ceiling); the other 10 settings are skipped. All 7 sections are built so that the type list and the pooled consensus table match.
2. export_patients: load_scrna is replaced. The shared gene list is the committed notebook_data/snu21/genes.txt (asserted equal to the panel-order filter that prepare_gbm applies); the scRNA arrays scrna_expr.npy and scrna_meta.csv are NOT rebuilt (the scRNA matrix was not downloaded): they are COPIED from the original patient folders, so their equality below is by construction.
3. type_frequencies is not run (needs the UCSC scRNA meta); the committed results/type_frequencies_raw.json is used by the downstream checks.
4. xenium_unlabeled_counts.npy and scale_counts.npz (SNU18, SNU25, SNU33; SNU21 has none in the original either) come from the two removed scripts, ported verbatim (imports from niche.data instead of src/common).

Python: /mnt/disks/gse311112/niche_transfer/env (scanpy 1.11.3, squidpy 1.8.2), run with PYTHONDONTWRITEBYTECODE=1 and caches redirected to the rebuild folder (nothing written under /mnt/disks/gse311112).

## Result per patient and file

Each file: byte comparison, and for arrays / tables / json every key or column (shape, dtype, exact equality, max abs difference, row and column order). Full table: rebuild_comparison.csv.

| patient | file | byte-identical | keys / columns compared | all identical | max abs diff |
|---|---|---|---|---|---|
| SNU18 | ceiling.json | yes | 8 | yes | 0 |
| SNU18 | genes.txt | yes | 1 | yes | n/a |
| SNU18 | scale_counts.npz | yes | 9 | yes | 0 |
| SNU18 | scrna_expr.npy | yes | 1 | yes | 0 |
| SNU18 | scrna_meta.csv | yes | 5 | yes | n/a |
| SNU18 | step10/all_counts.npz | yes | 2 | yes | 0 |
| SNU18 | step10/all_edges.npy | yes | 1 | yes | 0 |
| SNU18 | step10/all_obs.csv | yes | 8 | yes | 0 |
| SNU18 | step10/all_total.npy | yes | 1 | yes | 0 |
| SNU18 | step10/held_tiles.json | yes | 26 | yes | 0 |
| SNU18 | step10/regional100_counts.npy | yes | 1 | yes | 0 |
| SNU18 | xenium_composition.npy | yes | 1 | yes | 0 |
| SNU18 | xenium_expr.npy | yes | 1 | yes | 0 |
| SNU18 | xenium_meta.csv | yes | 11 | yes | 0 |
| SNU18 | xenium_neighbor_counts.npy | yes | 1 | yes | 0 |
| SNU18 | xenium_unlabeled_counts.npy | yes | 1 | yes | 0 |
| SNU21 | ceiling.json | yes | 8 | yes | 0 |
| SNU21 | genes.txt | yes | 1 | yes | n/a |
| SNU21 | scrna_expr.npy | yes | 1 | yes | 0 |
| SNU21 | scrna_meta.csv | yes | 5 | yes | n/a |
| SNU21 | step10/all_counts.npz | yes | 2 | yes | 0 |
| SNU21 | step10/all_edges.npy | yes | 1 | yes | 0 |
| SNU21 | step10/all_obs.csv | yes | 8 | yes | 0 |
| SNU21 | step10/all_total.npy | yes | 1 | yes | 0 |
| SNU21 | step10/held_tiles.json | yes | 28 | yes | 0 |
| SNU21 | step10/regional100_counts.npy | yes | 1 | yes | 0 |
| SNU21 | xenium_composition.npy | yes | 1 | yes | 0 |
| SNU21 | xenium_expr.npy | yes | 1 | yes | 0 |
| SNU21 | xenium_meta.csv | yes | 11 | yes | 0 |
| SNU21 | xenium_neighbor_counts.npy | yes | 1 | yes | 0 |
| SNU21 | xenium_unlabeled_counts.npy | yes | 1 | yes | 0 |
| SNU25 | ceiling.json | yes | 8 | yes | 0 |
| SNU25 | genes.txt | yes | 1 | yes | n/a |
| SNU25 | scale_counts.npz | yes | 9 | yes | 0 |
| SNU25 | scrna_expr.npy | yes | 1 | yes | 0 |
| SNU25 | scrna_meta.csv | yes | 5 | yes | n/a |
| SNU25 | step10/all_counts.npz | yes | 2 | yes | 0 |
| SNU25 | step10/all_edges.npy | yes | 1 | yes | 0 |
| SNU25 | step10/all_obs.csv | yes | 8 | yes | 0 |
| SNU25 | step10/all_total.npy | yes | 1 | yes | 0 |
| SNU25 | step10/held_tiles.json | yes | 19 | yes | 0 |
| SNU25 | step10/regional100_counts.npy | yes | 1 | yes | 0 |
| SNU25 | xenium_composition.npy | yes | 1 | yes | 0 |
| SNU25 | xenium_expr.npy | yes | 1 | yes | 0 |
| SNU25 | xenium_meta.csv | yes | 11 | yes | 0 |
| SNU25 | xenium_neighbor_counts.npy | yes | 1 | yes | 0 |
| SNU25 | xenium_unlabeled_counts.npy | yes | 1 | yes | 0 |
| SNU33 | ceiling.json | yes | 8 | yes | 0 |
| SNU33 | genes.txt | yes | 1 | yes | n/a |
| SNU33 | scale_counts.npz | yes | 9 | yes | 0 |
| SNU33 | scrna_expr.npy | yes | 1 | yes | 0 |
| SNU33 | scrna_meta.csv | yes | 5 | yes | n/a |
| SNU33 | step10/all_counts.npz | yes | 2 | yes | 0 |
| SNU33 | step10/all_edges.npy | yes | 1 | yes | 0 |
| SNU33 | step10/all_obs.csv | yes | 8 | yes | 0 |
| SNU33 | step10/all_total.npy | yes | 1 | yes | 0 |
| SNU33 | step10/held_tiles.json | yes | 23 | yes | 0 |
| SNU33 | step10/regional100_counts.npy | yes | 1 | yes | 0 |
| SNU33 | xenium_composition.npy | yes | 1 | yes | 0 |
| SNU33 | xenium_expr.npy | yes | 1 | yes | 0 |
| SNU33 | xenium_meta.csv | yes | 11 | yes | 0 |
| SNU33 | xenium_neighbor_counts.npy | yes | 1 | yes | 0 |
| SNU33 | xenium_unlabeled_counts.npy | yes | 1 | yes | 0 |

Files missing in the rebuild or extra in it: 0.
Summary: 63 files compared; byte-identical 63; keys/columns not identical 0.


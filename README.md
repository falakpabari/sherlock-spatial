# sherlock-spatial

COMS 4762 project (Falak Pabari, solo): estimating niche effects on glioblastoma myeloid cells with a SHERLOCK-style perturbation model. Cells in a Xenium spatial section are treated as "perturbed" by the cell types around them (neighbor-type fractions, Delaunay graph, 50 um cap), and SHERLOCK ([azizilab/SHERLOCK](https://github.com/azizilab/SHERLOCK)) is compared with cell-type-only and linear baselines against a noise ceiling. It is the sequel to the BMCS 4480 project `niche-project` (https://github.com/falakpabari/niche-project); `spatialkit/` comes from that project and the Xenium data are the same.

## Status
Interim report done (`INTERIM_REPORT.md`; run log in `STATUS.md`). F1 to F6 follow-ups done (see below).

## Layout
- `spatialkit/` graphs, neighbor composition, spatial holdouts, split-half noise ceiling (numpy and scipy only)
- `week1/` numbered scripts (01 EDA, 02 Norman example, 03 build input, 04 to 07 SHERLOCK and baselines, 08 aggregate, 09 to 14 follow-ups), `paths.py` (data locations), `queue_*.sh` (batch runs)
- `scripts/prepare_sections.py` builds the per-section h5ad files (config in `config.yaml`)
- `tests/test_smoke.py` synthetic-data test of `spatialkit`
- `results/`, `figures/` committed tables and plots; `work/` (not tracked) generated inputs, checkpoints, logs
- `STATUS.md`, `INTERIM_REPORT.md`, `SHERLOCK_INPUT_FORMAT.md` documentation

## Quick start
```
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
python tests/test_smoke.py          # spatialkit, synthetic data
python week1/08_aggregate.py        # rebuilds the interim tables and figure from the committed results/
```
Full pipeline (needs the data below; heavy steps need the optional SHERLOCK and torch lines of `requirements.txt`):
`scripts/prepare_sections.py` -> `week1/01_eda.py` (also needs `CellChatDB.human.rda` in the data folder) -> `week1/03_build_input.py` (writes `work/spatial_input_myeloid.h5ad`) -> `week1/04_sherlock_snu21.py`, `06_baselines_folds.py`, `07_sherlock_variants.py` (or `queue_*.sh`, `PYTHON=... bash week1/queue_item1.sh`), `10_linear_suite.py` -> `08_aggregate.py`, `09_control_agreement_centered.py`, `14_aggregate_items.py`. `02_norman_example.py` needs a clone of SHERLOCK in `work/SHERLOCK`. Details and run times are in `STATUS.md`.

## Data (not committed)
Everything is read from one folder, `data/` or `$SPATIAL_DATA`: the extracted Xenium sections, the authors' per-cell label table and anatomical-feature tables (paths in `config.yaml`), and then `h5ad/<section>.h5ad`. Sources are the Zenodo records listed in `docs/DATA.md` of https://github.com/falakpabari/niche-project. The authors' gene-panel table is not redistributed; the 63 myeloid-state genes derived from it are in `results/spatial_input/myeloid_state_63_genes.csv`.

## spatialkit
The code in `spatialkit/` is lifted from the BMCS 4480 pipeline (`src/` of the 4480 repo) so that both projects use the same, already-validated definitions of spatial graphs, neighborhood composition, holdouts and noise ceilings. It depends only on numpy and scipy and does not import anything from the 4480 code or config.

| module | what it provides | origin in the 4480 code |
|---|---|---|
| `graphs.py` | `build_graph(xy, "delaunay_50" / "radius_50" / "knn_10")` (Delaunay edges longer than the cap removed; default 50 um), `graph_stats` | `02_graphs.py` (squidpy there; scipy here, same edge rule) |
| `composition.py` | `neighbor_composition(A, labels, n_types, mode="exclude"/"count")` | `03_composition_niches.py` |
| `holdout.py` | `holdout_block` (whole tiles of a 5 x 5 grid until 20% of cells are held out), `holdout_random` (same size), deterministic in (seed, repeat) | `mlplib.py` (`tile_ids`, `holdout_block`, `holdout_random`) |
| `ceiling.py` | `split_half_ceiling` (two disjoint random halves of each cell's neighbors, R2, r, Spearman-Brown 2r/(1+r)), `r2` | `09_noise_ceiling.py` |

Check: `python tests/test_smoke.py` (synthetic data; graphs, composition, holdouts, ceiling).

### F items on SEA-AD cortex (script 17)
`SEAAD_H5AD=<path>/SEAAD_MTG_MERFISH.2024-12-11.h5ad python scripts/17_f_items_seaad.py` (about 4 min, 16 GB RAM) re-runs the 15_f_items suite on SEA-AD human MTG MERFISH (140 genes, 27 donors, Delaunay 100 um) with neurons and microglia (low signal) as focal types and data-driven focal/other marker gene sets. Outputs: `results/final/f_items_seaad*.csv`, `f_items_seaad_notes.md`, `figures/f_gain_seaad_{neurons,microglia}.png`. The h5ad is not committed.

## What to carry over as protocol (from the 4480 results)
- Report every accuracy as a fraction of a noise ceiling; a model that "beats a baseline" without a ceiling says little (4480: composition ceiling 0.41 block / 0.43 random, SIMVI shift 0.80 / 0.82).
- Use both spatial-block and random-cell holdouts; the block regime is the harder one (kNN regression 66% vs 84% of the composition ceiling).
- Neighborhood-composition targets are partly spillover (neighbor-type marker transcripts in the cell's own counts): with only myeloid/microglia marker genes as input the composition falls to 42-55% of its ceiling. Decide up front which genes may enter, and run the restricted-gene control.
- A positive control for any term that is meant to use spatial structure (4480: coordinate recovery with the Gromov-Wasserstein structure weight; it failed, so the structure term was dropped).

## What is not shared with the 4480 project
Models, targets and questions differ: 4480 is about transferring niche signal to dissociated scRNA (encoder, optimal transport baseline, outlier flags, conformal coverage); this project is about SHERLOCK within spatial data. Shared: the Xenium data download, TERRA as a baseline, and this utility code. This is disclosed in the 4480 proposal (v2) and has to be disclosed to the 4762 instructor too.

## What is not shared with the 4480 project
Models, targets and questions differ: 4480 is about transferring niche signal to dissociated scRNA (encoder, optimal transport baseline, outlier flags, conformal coverage); this project is about SHERLOCK within spatial data. Shared: the Xenium data download, TERRA as a baseline, and this utility code. This is disclosed in the 4480 proposal (v2) and has to be disclosed to the 4762 instructor too.

## Next steps (proposals, not done)
1. Port the two SNU21 evaluation harnesses (`src/07_ot_mapping.py` holdout loop, `src/21_mlp_encoder.py` of the 4480 repo) as thin examples that call `spatialkit` instead of the 4480 config.
2. Decide the SHERLOCK target: perturbation shift of a latent baseline vs the niche composition; define its split-half ceiling with `split_half_ceiling` before fitting anything.
3. Reproduce the 4480 numbers (graph degree, ceiling 0.41 / 0.43) from `spatialkit` on SNU21 as a regression test before using it on new data.

## License
MIT, see `LICENSE`.

## Processed data
The processed input `spatial_input_myeloid.h5ad` (about 164 MB), the `results/final/` tables and the two gain figures are in a Google Drive folder: https://drive.google.com/drive/folders/1XFnpMBX4DxBtcOkvrn2cuBPlassibjos?usp=sharing . Download the h5ad and point the scripts at it:
```
export SPATIAL_INPUT=/path/to/spatial_input_myeloid.h5ad      # or place it at data/spatial_input_myeloid.h5ad
```
The folder has a README.txt that lists each file and the script that reads it.

## F1 to F6 follow-ups
`scripts/15_f_items.py` runs the final-report items with ridge models (about 2 minutes on a laptop): F1 spillover split (348 genes = 63 myeloid-state + 285 other), F2 contrast r score, F3 saturation control, F4 gain vs spread, F5 leave-one-patient-out, F6 decision rule. It needs `spatial_input_myeloid.h5ad` (built by `week1/03_build_input.py`, about 164 MB, not committed): set `SPATIAL_INPUT=/path/to/spatial_input_myeloid.h5ad` or place it at `$SPATIAL_DATA/spatial_input_myeloid.h5ad` (default `data/`). The script exits with a message if it is missing.
```
SPATIAL_INPUT=path/to/spatial_input_myeloid.h5ad python3 scripts/15_f_items.py            # writes results/final/ and figures/f_gain_*.png
python3 scripts/15_f_items.py --quick                                                    # smoke test, writes work/quick/
```
Outputs: `results/final/` (f_items.csv, f_items_summary.csv, f_decision.txt, f_items_notes.md), `figures/f_gain_within.png`, `figures/f_gain_lopo.png`; results in `STATUS.md`.

New files (scripts/16_extra_runs.py; needs the 4480 SNU21 nuclear count file for item 1 and a CellChatDB.human export for item 3, neither committed): `results/final/f_nuclear.csv` and `f_nuclear_notes.md` (nucleus-only vs depth-matched whole-cell refit), `results/final/interaction_genes.csv` and `figures/interaction_genes.png` (per-gene held-out R2 gain of pairs beyond squares), `results/final/lr_pairs.txt` and `lr_pairs.csv` (CellChatDB human pairs fully on the 348-gene panel).

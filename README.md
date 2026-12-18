# sherlock-spatial: neighbor-type effects on glioblastoma myeloid cells

Estimating niche effects on glioblastoma myeloid cells with a SHERLOCK-style perturbation model. In a four-patient Xenium atlas I treat the fractions of neighboring cell types as the perturbation and cells with few non-myeloid neighbors as the control, and I compare additive, squares and pairwise ridge models against a split-half noise ceiling. The effects are close to additive with saturation: the small gain from pairwise products within a patient does not transfer to held-out patients.

![Gain from the pairwise products after squares, leave-one-patient-out](figures/f_gain_lopo.png)

## Quick start
```
python3 -m venv .venv && . .venv/bin/activate && pip install -r requirements.txt
export SPATIAL_INPUT=/path/to/spatial_input_myeloid.h5ad    # download from the Drive folder, see Data
python scripts/05_f_items.py                       # additive / squares / pairs tables and the decision (about 2 min)
python scripts/06_nuclear.py --counts snu21_myeloid_counts.npz --meta xenium_meta.csv --genes genes.txt
python scripts/07_interaction_genes.py             # add --cellchat-dir DIR for the ligand-receptor count
SEAAD_H5AD=/path/to/SEAAD_MTG_MERFISH.2024-12-11.h5ad python scripts/08_seaad.py    # cortex check, about 2 to 4 min
cd report && pdflatex report && bibtex report && pdflatex report && pdflatex report
```
Run order, times and notes: [docs/REPRODUCE.md](docs/REPRODUCE.md).

## Test run (no downloads)
```
python tests/test_smoke.py          # spatialkit on synthetic data
python scripts/09_aggregate.py      # regenerates the interim tables from the committed results/
```

## Layout
- `spatialkit/`: graphs, neighbor composition, holdouts and noise ceiling (shared with niche-project, my other course project)
- `sherlock_spatial/`: shared code of the scripts: `data.py` (paths, input, helpers), `models.py` (ridge suite, contrast r), `sherlock_runs.py` (SHERLOCK run wrapper)
- `scripts/`: `01_prepare_sections.py` to `09_aggregate.py`, in run order
- `results/`: the tables the report reads; `figures/`: the figures in the report
- `report/`: `report.tex`, `report.pdf`, `refs.bib`, `numbers.md` (every number the report cites, with its source file)
- `docs/`: `DATA.md`, `REPRODUCE.md`, `interim_report.md`; `tests/test_smoke.py`

## Data
The processed input (about 164 MB) is in the Drive folder https://drive.google.com/drive/folders/1XFnpMBX4DxBtcOkvrn2cuBPlassibjos?usp=sharing. Sources and format: [docs/DATA.md](docs/DATA.md). Point the scripts at it with `SPATIAL_INPUT=/path/to/spatial_input_myeloid.h5ad` (or place it at `data/spatial_input_myeloid.h5ad`).

## Report
[report/report.pdf](report/report.pdf)

## Citation
- Zhang M, Myers JD, Shi L, et al. SHERLOCK: Structured representation learning and causal inference of downstream perturbation effects. bioRxiv 2026. doi:10.64898/2026.09.25.754573
- Sonpatki P, Park HJ, Xing YL, et al. A spatially resolved human glioblastoma atlas reveals distinct cellular and molecular patterns of anatomical niches. Nature Communications 2026. doi:10.1038/s41467-026-69716-2 (Xenium data)

## License
MIT, see LICENSE.

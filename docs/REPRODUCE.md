# Reproduce

Set up once:
```
python3 -m venv .venv && . .venv/bin/activate && pip install -r requirements.txt
export SPATIAL_INPUT=/path/to/spatial_input_myeloid.h5ad     # processed input, see docs/DATA.md (default data/spatial_input_myeloid.h5ad)
```
`SPATIAL_DATA` moves the data folder (raw downloads, per-section h5ad files); `SPATIAL_INPUT` points straight at the processed input. Every script is run from the repo root and writes to `results/` and `figures/` (scratch and per-run outputs go to `work/`, not tracked).

## Scripts, run times, outputs
Times are from a laptop CPU (5 to 8 cores), measured on the final layout unless marked "earlier".

| script | what it does | time | writes |
|---|---|---|---|
| `01_prepare_sections.py` | one h5ad per Xenium section from the raw downloads and the authors' labels (needs scanpy, pyyaml, `config.yaml`) | not timed | `data/h5ad/` |
| `02_build_input.py` | builds `spatial_input_myeloid.h5ad`: neighbor-type fractions, pair labels, both control definitions, holdouts | about 1.5 min (earlier) | `$SPATIAL_INPUT`, `results/input_build_summary.json`, gene lists |
| `03_sherlock.py <variant> <control> <fold>` | one SHERLOCK run on SNU21 (needs azizilab-sherlock and torch); variants `v1`, `v1_placebo`, `retune`, `retune_dose`, `retune_set`, `*_placebo` | about 4 to 7 min per run (earlier) | `work/sherlock_variants/<run>/summary.json` |
| `04_baselines.py` | five-fold baselines and shuffled-neighborhood placebo on SNU21 | about 10 s | `results/baselines_fold_metrics_*.csv` |
| `05_f_items.py` | ridge suite: additive, +squares, +pairs; three gene sets; within patient and leave-one-patient-out; decision rule | about 2 min | `results/f_items.csv`, `f_items_summary.csv`, `f_decision.txt`, `figures/f_gain_*.png` |
| `06_nuclear.py` | nucleus-only vs depth-matched vs full whole-cell refit on SNU21 | about 25 s | `results/f_nuclear.csv` |
| `07_interaction_genes.py` | per-gene held-out R2 gain of the pairwise model; with `--cellchat-dir` also the ligand-receptor pair count | about 5 s | `results/interaction_genes.csv`, `lr_pairs.csv`, `figures/interaction_genes.png` |
| `08_seaad.py` | the same suite on SEA-AD cortex (neurons and microglia as focal types), 16 GB RAM | about 2 to 4 min | `results/f_items_seaad.csv`, `f_items_seaad_gene_sets.csv` |
| `09_aggregate.py` | rebuilds the interim tables and the additive bar chart from the committed results | seconds | `results/baselines_5fold.csv`, `sherlock_fold0.csv`, `sherlock_paired_comparisons.csv`, `figures/additive_fraction_ceiling.png` |

Commands:
```
python scripts/01_prepare_sections.py
python scripts/02_build_input.py
python scripts/03_sherlock.py retune lowfrac 0             # variant, control definition, fold; NT=24 threads, SEED=1 for another seed
python scripts/04_baselines.py
python scripts/05_f_items.py                               # --quick for a one-patient smoke test (writes work/quick/)
python scripts/06_nuclear.py --counts snu21_myeloid_counts.npz --meta xenium_meta.csv --genes genes.txt
python scripts/07_interaction_genes.py --cellchat-dir /path/to/cellchat_export
SEAAD_H5AD=/path/to/SEAAD_MTG_MERFISH.2024-12-11.h5ad python scripts/08_seaad.py
python scripts/09_aggregate.py
```
SHERLOCK resets torch to 32 threads regardless of `NT`, so run one heavy SHERLOCK job at a time. `09_aggregate.py` reads the run summaries from `results/sherlock_runs.csv` (one row per run); if `work/sherlock_variants/*/summary.json` exist it rebuilds that table from them. The per-run SHERLOCK folders and the November linear suite behind `results/linear_suite_folds_metrics.csv` (read by the sanity check in `05_f_items.py`) are in the git history, tag `before-organize`.

Report: `python report/make_report_values.py && python report/check_numbers_md.py`, then in `report/`: `pdflatex report && bibtex report && pdflatex report && pdflatex report`.
Rerunning on another machine gives the same tables up to floating-point noise (differences near 1e-12 in `f_items.csv`, `f_nuclear.csv`, `interaction_genes.csv`).

## Notes carried over from the analysis logs

### F items (scripts/05_f_items.py)
- The additive fit is weaker on the 63 myeloid-state genes than on the 285 others (SNU21 0.839 vs 0.917 of ceiling; leave-one-patient-out 0.534 vs 0.737), so the headline score is carried by genes where neighbor-marker spillover is likely, and the 63 genes are the harder target.
- The contrast score (per-gene mean over labels removed) is the stricter one. The pooled score changes the within-patient conclusion for SNU21 (pooled gain after squares -0.0030, 2 of 5 folds positive; contrast gain +0.0049, 5 of 5). The mean additive r within patient on 63 genes is 0.748 contrast vs 0.686 pooled, with ceilings 0.853 vs 0.867.
- Some SNU25 scores exceed 1.0 of the ceiling, so the split-half ceiling is slightly conservative there.
- The set-composition SHERLOCK model was run in November, before the decision rule was fixed (rule: gain after squares positive in all 5 folds within SNU21 and in at least 3 of 4 held-out patients). Its result, +0.004 +- 0.016 over the pair-label model, higher in 2 of 5 folds, is stored in `results/f_items_summary.csv` (`setting=november_sherlock_run_before_decision`) and `results/sherlock_paired_comparisons.csv`.

### Nuclear refit (scripts/06_nuclear.py)
- Matching: all 34,321 SNU21 cells (31,252 myeloid and 3,069 microglia) are in the nuclear count file, one to one by cell id (34,321 of 34,321). 347 of 348 panel genes are in the nuclear gene list; CEACAM8 is absent, so the three matrices share 347 genes and the non-myeloid set is 284 genes there (the file labels it `non285`). On matched genes the whole-cell counts equal the SHERLOCK input counts exactly.
- Matrices: nuclear = transcripts overlapping the nucleus; whole-cell depth-matched = whole-cell counts thinned per cell to that cell's nuclear total by a multivariate hypergeometric draw (rng seed 0, a single thinning draw); whole-cell full = all transcripts. log2 CPM is computed after thinning, so each matrix is normalised to its own per-cell total. Median counts per cell: whole 335, nuclear 65; 93 cells have zero nuclear counts (kept).
- Caveats: the score is a fraction of each matrix's own ceiling, and the nuclear ceiling is estimated from fewer counts, so fractions are not absolute signal (compare the `r_contrast` and `ceiling` columns too). The nuclear pairwise gain on the 285 set is zero (-0.0004 +- 0.0034, 3 of 5 folds); on the 63 set it is +0.0066 +- 0.0034 nuclear against +0.0131 +- 0.0036 depth-matched, a difference of about 2 sd of the fold spread with 5 folds and one thinning draw. Folds share cells and tiles, so they are not independent. Thinning removes the nucleus-versus-cytoplasm location only partly, so depth matching isolates depth, not compartment.

### SEA-AD (scripts/08_seaad.py)
- Data: 1,887,729 cells, 140 genes (blank probes dropped), 69 sections, 27 donors, 8 coarse types. Delaunay graph with edges over 100 um removed. Design columns are the non-focal types. Cells with no labelled neighbor are dropped. Expression is log1p(CP10K) converted to log2.
- Control strata: donor x supertype (the GBM strata were patient x anatomical feature x subtype; there is no anatomical feature here, supertype is the subtype analogue). Controls are the lowest 10 percent of non-focal fraction (`lowfrac`) or the closest 10 percent to the donor mean composition (`avgcomp`) within each stratum.
- Gene-set rule: the GBM 63/285 split is not a data-driven rule. The 63 genes are those whose cell-type annotation in the authors' Xenium panel table contains Mg, Mac, Monocyte, DC or Granulocyte, and the 285 are all other panel genes. SEA-AD has no such annotation, so that rule could not be reused and a data-driven analogue was used: per gene, mean log expression in each of the 8 types; focal-type markers are genes whose highest mean over the focal type(s) exceeds the highest mean over all non-focal types by at least 0.3 log2 units (about 1.23-fold), other-type markers the reverse, and genes within 0.3 stay only in the full set. The threshold 0.3 is a choice, not tuned. Neurons (excitatory + inhibitory pooled): 56 focal markers, 70 other markers, 14 in neither (140 total). Microglia as focal type has only 2 focal markers (CD74, CTSS), so that column is uninformative and microglia results overall are low signal.
- Ceiling caveat: fractions of ceiling exceed 1.0 within donor (1.18 to 1.29), more than the GBM SNU25 case. The split-half ceiling is computed on the held-out 20 percent block only (few cells per label, noisy control mean) and is conservative; within-donor and leave-one-donor-out scores are not on a comparable footing, but gains within a setting are comparable between models. One seed, 5 folds, fold sd across the 5 block folds only; ridge penalty fixed at 1.0 (no 0.1 sensitivity run). Neuron-rich surroundings give all-zero design rows, and the lowest-fraction controls are largely those cells.

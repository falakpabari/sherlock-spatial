# Breadth suite, SIMVI melanoma TMA CosMx (Zenodo 14708000; macrophage focal, 11 scored patients; T CD8 secondary in tcd8/)

Preregistration: docs/PREREGISTRATION_BREADTH.md (with amendments). Gene-set files (commit bb6ff35, before any fit): reference_*.csv. Claims: ../BREADTH.md. Deviations: ../DEVIATIONS.md (M1 to M9).
Data: Melanoma_5612.h5ad (md5 679da7c91a3563fc412eef5edbac851c), not committed.

Run (one step per process): NICHE_DIR=... python3 scripts/breadth_a.py simvi_melanoma STEP --workers 3 (STEP = within, loso, oracle, survey10, survey3, survey1, placebo); python3 scripts/breadth_b_melanoma.py simvi_melanoma; python3 scripts/breadth_a_summary.py simvi_melanoma; python3 scripts/breadth_b.py simvi_melanoma; python3 scripts/breadth_summary.py. T CD8: simvi_melanoma_tcd8 (summaries: simvi_melanoma/tcd8).
A_*.csv: direction A (A_summary.csv: *_tiles = 5-tile scoring, other LOSO-type columns = all cells). B_summary.csv and raw/B_*.csv: direction B (no valid unit). sections.csv: cells and ceilings per core.

# Breadth suite, CosMx NSCLC (He 2022; 5 patients, 8 slides), focal = myeloid lineage: SECOND READING, POST HOC

Declared after the registered NSCLC (plasmablast) results were seen: docs/PREREGISTRATION_BREADTH.md, amendment fourth entry (commit 7609d22). Focal labels committed before any myeloid fit (focal_choice.json, commit c5f5ab9). It never replaces the registered NSCLC row (../README.md, ../../BREADTH.md appendix).
Focal = Giotto `cell_type` labels macrophage, monocyte, mDC, pDC, neutrophil, mast (170,561 cells). Direction B: all genes only; interaction genes not applicable (no gene sets).
Data: on the VM in ~/ss_work/nsclc (as the registered run); only tables came back.

Run (same scripts and settings as the registered run; separate NSCLC_CACHE): scripts/breadth_a.py cosmx_nsclc_myeloid STEP (build, ctx; within, loso, oracle, survey10, survey3, survey1, placebo); scripts/breadth_b_nsclc.py cosmx_nsclc/myeloid; scripts/breadth_b.py cosmx_nsclc/myeloid; scripts/breadth_a_summary.py cosmx_nsclc/myeloid; scripts/breadth_second_readings.py; scripts/breadth_summary.py.
A_*.csv: direction A (A_summary.csv: *_tiles = 5-tile scoring, other LOSO-type columns = all cells). B_*.csv and raw/B_*.csv: direction B. sections.csv: cells and ceilings per slide.

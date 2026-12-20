# Breadth suite, CosMx NSCLC (He 2022; 5 patients, 8 slides; focal = plasmablast)

Preregistration: docs/PREREGISTRATION_BREADTH.md (with amendments). Focal type and gene sets (commit before any fit): ../nsclc_focal_rule.csv, focal_choice.json, reference_*.csv. Claims: ../BREADTH.md. Deviations: ../DEVIATIONS.md (N1 to N10).
Data (not committed, kept on the VM in ~/ss_work/nsclc): the eight per-slide flat-file archives and the Giotto object of s3://nanostring-public-share/SMI-Compressed/.

Run: niche-project scripts/prepare_external.py --steps lung_labels,lung_compact; then, with NSCLC_DATA (compact folders), NSCLC_CACHE and NICHE_DIR set: python3 scripts/breadth_nsclc_focal.py; scripts/breadth_a.py cosmx_nsclc STEP (build, ctx first; then within, loso, oracle, survey10, survey3, survey1, placebo); scripts/breadth_b_nsclc.py; scripts/breadth_b.py cosmx_nsclc; scripts/breadth_a_summary.py cosmx_nsclc; scripts/breadth_second_readings.py; scripts/breadth_summary.py.
A_*.csv: direction A (A_summary.csv: *_tiles = 5-tile scoring, other LOSO-type columns = all cells). B_*.csv and raw/B_*.csv: direction B (2 units). sections.csv: cells and ceilings per slide.

# Step 6 Baysor pilot: PARTIAL (pilot, crop of SNU21, not comparable to the SNU21 tables)

Status: stopped after the Baysor run because free disk fell to about 0.5 GB (limit 2 GB). The count matrix, label transfer and F-suite parts have not been run.

## Finding that changes the plan
The tarball cells table lists 651,590 cells for the whole slide, but transcripts.csv.gz holds only 95,174 cells (the SNU21 section; 40,277,906 transcripts, all assigned to a native cell, none unassigned). A 100,000-cell crop is therefore the whole section. Pilot crop used instead: centred square with 19,999 native cells.

## Crop (scripts/step6_pilot_1_crop.py)
Centre (5327.0, 2916.0) um (median of section cell centroids), side 2485.8 um, 19,999 cells, 9,147,857 panel-gene transcripts (7,431,672 after qv >= 20), median native radius 9.05 um, median 346 transcripts per native cell. Crop written as parquet (scratch only, not committed).

## Baysor 0.9.0 (cpp-0.9.0, macos-arm64; tarball sha256 6543299...999f matches SHA256SUMS; `baysor --version` = 0.9.0)
`baysor run -x x_location -y y_location -z z_location -g feature_name --qv-column qv --min-qv 20 -s 9.0 -m 10 --prior-segmentation-confidence 0.2 --n-clusters 4 --polygon-format none --count-matrix-format tsv --output-style parquet --skip-ncv-color -o seg20k crop20k_transcripts.parquet :prior`
(`:prior` = native cell code per transcript, 0 = none. Scale 9.0 = median native cell radius; min molecules 10; default confidence 0.2; 8 threads.)
Result: exit 0, wall 270.9 s, user 1601 s, max RSS 2.93 GB, peak memory footprint 4.12 GB. Baysor cells: 21,342 (native 19,999). Baysor ran without edits or crashes on macOS.
Notes: molecules.parquet has no transcript id (join back to native cells by gene + x/y/z); the 0.9.0 binary writes polygons even with polygon-format none (not needed; cell_boundaries_3d.parquet can be skipped or deleted).

## Not done
Count matrix from segmentation, label transfer, F-suite load test, three-way table, extrapolation.
Extrapolation from this run only: whole section (95,174 cells, about 4.8x) would take roughly 25 to 40 min wall and 10 to 20 GB peak on this machine (rough guess, one data point, scaling unmeasured).

# Step 6 Baysor pilot (pilot, 19,999-cell centred square crop of SNU21, not comparable to the SNU21 tables)

All numbers below are pilot numbers from one crop on a laptop. They test the path, not the science.

## Crop (scripts/step6_pilot_1_crop.py)
The tarball cells table lists 651,590 cells for the whole slide, but transcripts.csv.gz holds only 95,174 cells (the SNU21 section; 40,277,906 transcripts, none unassigned), so a 100,000-cell crop would be the whole section.
Crop used: centred square, centre (5327.0, 2916.0) um (median of section cell centroids), side 2485.8 um, 19,999 native cells (8,640 myeloid or microglia), 9,147,857 panel-gene transcripts (7,431,672 with qv >= 20). Median native radius 9.05 um, median 346 transcripts per native cell. Crop written as parquet from a stream of the tarball (never extracted), 55 s.

## Baysor 0.9.0 (cpp-0.9.0, macos-arm64; tarball sha256 matches the published SHA256SUMS)
`baysor run -x x_location -y y_location -z z_location -g feature_name --qv-column qv --min-qv 20 -s 9.0 -m 10 --prior-segmentation-confidence 0.2 --n-clusters 4 --polygon-format none --count-matrix-format tsv --output-style parquet --skip-ncv-color -o seg20k crop20k_transcripts.parquet :prior`
Scale 9.0 = median native radius; 10 = minimum molecules per cell (the repo's QC minimum); prior = native cell code per transcript (`:prior`), default confidence 0.2; no tuning. 8 threads.
Result: exit 0, wall 270.9 s, user CPU 1601 s, max RSS 2.93 GB, peak memory footprint 4.12 GB (/usr/bin/time -l). Baysor cells 21,342 vs 19,999 native; 33,249 of 7.43M transcripts unassigned (0.4 percent).

## Counts and label transfer (scripts/step6_pilot_2_counts.py, about 6 s)
molecules.parquet has the same row order as the crop after the qv filter (checked row by row), so each molecule keeps its native cell. Counts use the 348 panel genes in the order of the processed input.
Rule: a Baysor cell takes the native cell holding most of its transcripts; a native myeloid cell is paired with the Baysor cell holding most of its transcripts; the pair is kept only if each is the other's best match (one-to-one). The corrected cell then carries the native label and neighbor fractions.
- Baysor cells whose majority native cell holds at least half of their transcripts: 85.8 percent (median share 0.77).
- Native myeloid cells with a corrected partner: 6,460 of 8,640 (74.8 percent). Corrected cells carrying a myeloid label: 6,460 of 21,342 (30.3 percent); the rest are not myeloid or have no native-label partner (labels for non-myeloid cells do not exist in the processed input).
- Native counts rebuilt from transcripts equal the processed input counts in 99.84 percent of entries.
- Median transcripts per cell for the 6,460 paired cells: native 385, nucleus-only 79, corrected 410.

## Load into the F suite (scripts/step6_pilot_3_fsuite.py, no edits to any existing script)
The F suite reads one file, spatial_input_myeloid.h5ad (myeloid cells only, with stored neighbor fractions, labels, control flags). The adapter copies the 6,460 paired SNU21 cells of that file, replaces X by the new counts (native whole-cell, nucleus-only, corrected) and writes three files in the identical format; `SPATIAL_INPUT` points the unedited scripts/05_f_items.py at each. Neighbor fractions, labels and control flags stay native, so only the measured expression differs.
Result: `scripts/05_f_items.py --quick --gene-sets all348,my63,non285` exited 0 on all three inputs (3 s each; quick = SNU21 only, 2 folds, 1 seed, lowfrac, alpha 1.0). Its November sanity check prints FAIL, as expected, because it compares a 6,460-cell crop with the full-section November number. Outputs: f05_quick_*_summary.csv, f05_quick_loadtest.json.
Limits: neighbor fractions come from the native segmentation; a full one-shot should recompute them from the corrected cells (needs labels for non-myeloid cells, not available locally).

## Pilot table (5 block folds, seed 0, lowfrac, ridge alpha 1.0; fractions of the ceiling; same 6,460 cells in every row)
| gene set | counts | additive fraction | gain after squares (sd, folds > 0 of 5) | shuffled-columns gain | net |
|---|---|---|---|---|---|
| my63 | native_whole | 0.7624 | -0.0022 (0.0175, 3) | -0.0005 | -0.0017 |
| my63 | native_nuclear | 0.7831 | -0.0177 (0.0292, 1) | -0.0069 | -0.0108 |
| my63 | corrected | 0.7711 | -0.0021 (0.0121, 2) | -0.0010 | -0.0011 |
| non285 | native_whole | 0.9307 | -0.0022 (0.0040, 1) | -0.0004 | -0.0018 |
| non285 | native_nuclear | 0.9223 | -0.0092 (0.0086, 0) | -0.0013 | -0.0079 |
| non285 | corrected | 0.9159 | -0.0014 (0.0039, 2) | -0.0004 | -0.0009 |

Gain after squares = score(pairs) minus score(squares); shuffled-columns gain = same with the pair columns row-shuffled; net = gain minus shuffled gain (pilot_table.csv, pilot_folds.csv). Differences between rows are within fold spread (sd 0.004 to 0.03 over 5 folds) on 6,460 cells, so this table shows the pipeline works, not that corrected counts differ from native. All gains are negative and net is negative, as in the confirmatory run. The 348-gene set was not run in the table (only in the quick load test).

## Extrapolation to the whole section (95,174 cells, about 4.8x the crop; estimate from one pilot run)
- Baysor time: 4.8 x 271 s is about 22 min if linear; allow up to 45 min if it scales worse. Transcripts about 35M after qv.
- Baysor RAM: 4.8 x 4.1 GB is about 20 GB peak footprint (this laptop has 16 GB, so use the VM).
- Disk: input parquet about 0.8 GB, Baysor outputs about 1.7 GB (molecules.parquet 313 MB here), plus the 1.07 GB gz stream; about 4 GB scratch.
- Counts script: seconds to a minute; F-suite adapter: minutes (the full 05 run is longer, not timed here).

## Fix or decide before the whole-section run
1. Plan for 95k cells, not 100k.
2. Use a machine with at least 32 GB RAM.
3. Delete or skip cell_boundaries_3d.parquet (Baysor writes polygons even with `--polygon-format none`).
4. molecules.parquet has no transcript id; rely on row order (asserted in the counts script) or join on coordinates.
5. Recompute neighbor fractions and controls from the corrected cells, which needs cell-type labels for non-myeloid cells (not in the processed input), and lets non-myeloid corrected cells be labelled (only 30 percent of corrected cells are labelled here).
6. Replace the NaN-safe string isin in the counts step with the map-based lookup already used (np.isin on 7M strings took many minutes).
7. Decide Baysor settings (scale, minimum molecules, prior confidence) once before the run; the pilot used untuned defaults.

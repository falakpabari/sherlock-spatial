# Plan: ONE real spillover-correction comparison on GBM SNU21 (nothing run; read-only inspection only)

## 1. What raw output is on disk (read-only ls/header reads)
- Only copy found: /Users/falakpabari/.claude/jobs/0f68b962/tmp/niche-project/external/snu21raw/data/ (1.2 GB):
  - SNU21.tar.gz, 1,259,875,210 B (NOT extracted). Contents (tar tzv): SNU21/transcripts.csv.gz 1,071,275,093 B; cells.csv.gz 24,063,846 B; cell_feature_matrix.h5 46,516,079 B; nucleus_boundaries.csv.gz 7,823,617 B; analysis.tar.gz 105,080,587 B; analysis_summary.html 16.8 MB; gene_panel.json 165,816 B; experiment.xenium.
  - snu21_myeloid_counts.npz 6,517,706 B: arrays all and nuc, each 34,321 myeloid cells x 347 genes; totals 12,119,158 (all, qv>=20) and 2,287,968 (nuclear, 18.9%).
- Not present under /Users/falakpabari/Desktop/BMCS4480/niche-project-clean/external/ (no snu21raw dir there).
- So: the FULL transcript table IS on disk, but only inside the tar.gz (stream it: tar xzOf SNU21.tar.gz ./SNU21/transcripts.csv.gz | zcat); an extracted CSV would be several GB uncompressed and does not fit in 1.8 GB free. The derived npz covers myeloid cells only and cannot feed any re-segmentation tool.
- transcripts.csv.gz header (verified): transcript_id, cell_id, overlaps_nucleus, feature_name, x_location, y_location, z_location, qv, fov_name, nucleus_distance. All requested columns present (x,y,z,cell_id,overlaps_nucleus,feature_name,qv) plus nucleus_distance. Example cell_id "fibnjpim-1" (10x string IDs; cell_id for unassigned: not checked).
- cells.csv.gz: 651,591 cells (verified, line count minus header); columns cell_id, x_centroid, y_centroid, transcript_counts, ..., cell_area, nucleus_area. Total transcripts not counted (needs a full pass); estimate ~100M rows from 1.07 GB gz (unverified estimate).
- Machine: 8 cores, 16 GB RAM (sysctl), 1.8 GB free disk (flag), no cargo installed, conda present.

## 2. Existing setup this must plug into
scripts/06_nuclear.py: inputs snu21_myeloid_counts.npz (all, nuc), xenium_meta.csv (cell_id order of the 34,321 myeloid cells), genes.txt (347); builds matrices {nuclear, wholecell_depthmatched (hypergeometric thinning to each cell's nuclear total), wholecell_full}, gene sets my63 and non285, models a_additive / b_squares / c_squares_pairs, writes results/f_nuclear.csv (fraction of ceiling and gain after squares). The comparison below adds a 4th matrix "corrected" to that script. Features (neighbour-type fractions) stay from the original segmentation; only the focal cell's expression matrix changes.

## 3. Per tool
| Tool | What runs on this input | Install (disk) | Whole SNU21 (est., 8-core M-series, 16 GB) | Cropped (~100k cells; ~15M transcripts) | Memory | Verdict |
|---|---|---|---|---|---|---|
| ProSeg (v3) | proseg --xenium on transcripts (parquet preferred), uses cell_id/overlaps_nucleus/qv as the starting assignment; --output-counts gives integer corrected counts per re-segmented cell; --nuclear-reassignment-prob (flag spelling to check in --help) models nuclear misassignment | cargo install proseg (needs rustup, roughly 1 to 2 GB toolchain plus build cache: estimate, unverified) or bioconda rust-proseg (osx-arm64 build: unverified) or BioContainers docker image | 4 to 12 h, high OOM risk at ~100M transcripts / 650k cells (estimate; ProSeg README only says silent crash/slowdown = out of memory). **ASK** | 0.5 to 1.5 h, ~6 to 10 GB (estimate) | high | FIRST (crop) |
| ovrlpy | Needs gene,x,y,z only; signal-integrity map flags vertical overlap; no recount. Use: drop transcripts in low-integrity pixels and recount myeloid cells (all vs nucleus) as a second "corrected" variant | pip install ovrlpy (python deps: polars, pandas; small, tens to a few hundred MB, estimate) | 0.5 to 1.5 h (earlier scoping estimate, unverified) | 5 to 15 min | moderate | second, cheap |
| Baysor 0.9 | De novo transcript clustering with prior segmentation (--prior-segmentation-confidence 0.2 default), needs transcripts x,y,gene,(z) + cell_id prior | Prebuilt binary documented only for Linux x86-64; Docker ghcr.io/kharchenkolab/baysor:0.9.0 would run emulated on Apple silicon (slow; unverified); macOS native: unverified | >24 h or OOM (earlier scoping estimate). **ASK** (and not advised) | tiles of 50 to 100k cells 1 to 6 h each | high | last / skip |
| SPLIT | Does not fit: needs RCTD on all cells with an annotated GBM reference (GBmap), R + Seurat + spacexr install (large, GBs); ~21 GB peak RAM reported | R packages | not feasible on 16 GB / 1.8 GB disk | not applicable | > 16 GB | skip |
Sources: ProSeg https://github.com/dcjones/proseg ; Baysor https://github.com/kharchenkolab/Baysor ; ovrlpy https://ovrlpy.readthedocs.io/stable/ ; SPLIT https://github.com/bdsc-tds/split ; earlier table results/followup/spillover_correction_tools.md. All runtimes are estimates; no tool publishes numbers for a 650k-cell Xenium section.

**Recommendation: ProSeg on a cropped region first** (it yields a real corrected count matrix; ovrlpy only flags). Whole-section ProSeg/Baysor are over 6 hours or OOM risk: **ASK** the owner before any whole-section run; the VM is hands-off until Nov 13 per memory notes (check date; today is after it, but still needs the owner's go-ahead) and the laptop disk needs an external drive.

## 4. Steps (all run on an external drive; install and outputs NOT on the 1.8 GB internal disk)
1. Choose crop: pick a rectangle (x_centroid/y_centroid from cells.csv.gz) with ~100k cells and >= 3,000 myeloid cells; record bounds (a pre-specified rule: largest-myeloid-count 3 mm x 3 mm window, no tuning on results). Padding margin 50 um around it for tool context.
2. Stream-filter transcripts: tar xzOf SNU21.tar.gz ./SNU21/transcripts.csv.gz | zcat | python (pandas chunks) keep rows inside crop+margin, write crop_transcripts.parquet (expected 100 to 300 MB, estimate) to the external drive. Keep all qv (ProSeg uses qv itself; for the final counts apply qv >= 20 to match earlier matrices).
3. Rebuild the two baseline rows on the crop with the existing logic of step11/count_nuclear.py: ALL (qv>=20) and NUC (overlaps_nucleus==1, qv>=20) counts for the crop's myeloid cells (cell order from xenium_meta.csv restricted to the crop).
4. Run ProSeg: proseg --xenium crop_transcripts.parquet --nthreads 6 --output-counts ... --output-cell-metadata ... (use the flags and spellings in proseg --help; fix seed notes: output is non-deterministic, so run 3 times and use all three for a spread).
5. Map ProSeg cells to the original myeloid cells: nearest centroid within 5 um (and area overlap), keep one-to-one matches; report how many of the crop's myeloid cells match (drop unmatched; rerun tables for the matched subset for ALL and NUC too so all three rows use identical cells). ProSeg README does not say how output IDs map to input IDs: this step is a design choice to verify.
6. Add a "proseg_corrected" matrix to scripts/06_nuclear.py (new copy scripts/10_spillover.py, do not edit 06): 347 genes, same lowfrac controls, ridge alpha 1.0, 5 block folds, seeds 0 to 2, gene sets my63 and non285 (the 63 and 285 sets), models a/b/c; depth-matching of whole-cell counts to the corrected totals as well (a corrected matrix has a different depth).
7. Output the three-row table per gene set (63, 285): whole-cell (full and depth-matched), nucleus-only, corrected; columns additive fraction of ceiling and gain after squares (b minus a? as in f_nuclear.csv: gain = squares minus additive; the decision metric "gain after squares" is c minus b, report both; same definitions as f_nuclear.csv), mean +/- sd over folds and seeds, n cells.
8. Optional second corrected row: ovrlpy-filtered recount (same crop), ~15 min.
Readout: if the gain after squares in the corrected row looks like the nucleus-only row (not the whole-cell row), the spillover explanation for the interaction gain is supported.

## 5. Questions for owner / Lingting
- Is a cropped comparison acceptable, or must it be the whole section (ASK; over 6 h / OOM)?
- Is ProSeg's re-segmentation the right "corrected" row, given it changes cell boundaries (mapping and unmatched-cell loss)?
- Use qv >= 20 for everything (as 06) or ProSeg defaults?
- External drive available for install and outputs?
Unverified: ProSeg macOS install route and peak memory; all runtime numbers; total transcript count; flag spellings.

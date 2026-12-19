# Step 6 scratch estimate: spillover correction (ProSeg) on one SNU21 section, laptop

Date 2026-12-19. Estimate only. Nothing extracted to disk, nothing installed, no VM command.
Counts were read by streaming the tarball through a pipe (no disk writes).

## Measured facts
| item | value |
|---|---|
| free disk (df, /Users/falakpabari) | 6.3 GiB (owner note said 7.6, earlier note 4.7) |
| laptop RAM | 16 GiB (hw.memsize 17179869184), 8 cores |
| SNU21.tar.gz | 1.26 GB |
| transcripts.csv.gz | 1.07 GB gz, 3.51 GB uncompressed, 40,277,906 transcripts (+header) |
| cells.csv.gz | 24 MB gz, 651,590 cells |
| nucleus_boundaries.csv.gz | 7.8 MB gz (no cell_boundaries file, no parquet, no morphology images in tarball) |
| other | cell_feature_matrix.h5 46.5 MB, analysis.tar.gz 105 MB, analysis_summary.html 16.8 MB, gene_panel.json, experiment.xenium |
| proseg / baysor / julia / cargo / rustc | none installed (no ~/.cargo) |
| ProSeg v3.2.0 on GitHub | no prebuilt release assets: needs `cargo install` (Rust toolchain) |
| Baysor 0.9.0 (C++) | prebuilt macos-arm64 binary 8 MB (no Julia needed for this release) |

Column header of transcripts: transcript_id, cell_id, overlaps_nucleus, feature_name, x_location, y_location, z_location, qv, fov_name, nucleus_distance. ProSeg reads this csv.gz directly (xenium preset), so full extraction is not required; a crop needs a filtered copy.

## Scratch table (GB)
| component | crop (~100k cells, ~6M tx) | whole section (651k cells, 40.3M tx) |
|---|---|---|
| Rust toolchain (rustup, minimal) | 1.2 | 1.2 |
| cargo build cache + registry for proseg | 1.5 | 1.5 |
| proseg binary | 0.02 | 0.02 |
| extracted/filtered transcripts csv | 0.55 (crop written once) | 0 if read from gz in place, else 3.5 |
| ProSeg outputs (expected counts, cell polygons, metadata, transcript metadata) | 0.4 | 2.5 (expected counts dense-ish 651k x 480 genes plus geojson polygons) |
| total | about 3.7 | about 5.2 (about 8.7 if transcripts extracted) |

Install can be deleted after the run (cargo clean, rustup self uninstall) to free about 2.7 GB, but peak need is what counts.

## RAM and runtime (estimates, not measured)
ProSeg keeps all transcripts, per-cell voxel state and per-transcript counts in memory. Rule of thumb from the ProSeg README and paper examples: roughly 0.3 to 0.5 KB per transcript plus per-cell overhead, and a few thousand sampler iterations (default 1000 burn-in style schedule with polygon updates).
| | crop | whole |
|---|---|---|
| RAM | about 3 to 5 GB (fits in 16 GiB) | about 15 to 25 GB (exceeds 16 GiB, would swap) |
| runtime on 8 cores | about 0.5 to 1.5 h (earlier scoping kept) | about 5 to 12 h (earlier 4 to 12 h kept; upper end likelier given swap risk) |

## Verdict
- Crop (~100k cells): fits on laptop (needs about 3.7 GB scratch, about 4 GB RAM, about 1 hour). Under the 5 GB threshold and under 6.3 GiB free, but only about 2.5 GB spare disk. Delete toolchain after.
- Whole section: exceeds 5 GB scratch (5.2 to 8.7 GB) and exceeds 16 GiB RAM: goes to the VM (hands-off until Nov 13, so owner must schedule).
- Baysor fallback: 8 MB prebuilt binary, no Julia, but also memory heavy on 40M transcripts, so same crop-only limit.
- Caveat: SNU21 is one whole Xenium sample (651k cells), so "one section" on the laptop must mean a crop. ProSeg on a crop spills edge cells, so choose a crop away from the tissue border.

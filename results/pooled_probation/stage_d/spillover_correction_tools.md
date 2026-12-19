# Table G: spillover / segmentation-error correction tools (scoping, nothing run)

Details in spillover_correction_tools.csv. Runtimes are ESTIMATES for a ~500k-1M cell Xenium section on a 16 GB Apple Silicon laptop; no tool gave absolute times for this size.

| Tool | One line | Input | Install / deps | GPU | Runs on SNU21 outputs? | Est. runtime | Link |
|---|---|---|---|---|---|---|---|
| Baysor | Re-segments transcripts into cells (Bayesian), optional prior mask | x,y,gene (z opt.) + optional prior | C++ binary/Docker (older Julia) | no | yes (transcripts + cell_id prior) | full section >24 h or OOM; 50-100k-cell tiles 1-6 h | https://github.com/kharchenkolab/Baysor |
| ProSeg | Probabilistic re-assignment of transcripts around initial nuclear/cell assignment; outputs corrected counts | transcripts csv.gz/parquet with prelim assignments (--xenium) | Rust (cargo/bioconda/Docker); spatialdata | no | yes, native input (cell_id, overlaps_nucleus, qv) | ~0.5-4 h, memory risk near 1M cells; crop if needed | https://github.com/dcjones/proseg ; https://pmc.ncbi.nlm.nih.gov/articles/PMC11071468 |
| ovrlpy | Maps vertical signal overlap, flags spatial doublets (QC, no recount) | gene,x,y,z transcripts | Python pip/bioconda; polars, pandas | no | yes (needs only transcripts with z) | ~0.3-1.5 h (8 workers) | https://ovrlpy.readthedocs.io/stable/ |
| SPLIT | Removes other-cell-type signal from counts using RCTD weights + reference | counts + RCTD results + reference profiles | R, install_github bdsc-tds/SPLIT; Seurat, spacexr (GitHub) | no | partly: needs full-section counts and an annotated reference | SPLIT ~4 min; RCTD 0.5-2 h; peak ~21 GB RAM | https://github.com/bdsc-tds/split |

Beyond the SNU21 outputs: none of the four needs morphology images. Baysor/ProSeg use the existing cell_id/overlaps_nucleus as prior. SPLIT needs the non-myeloid cells' counts plus a GBM snRNA/scRNA reference (GBmap is a candidate). ovrlpy needs z_location (present in Xenium transcripts).

Cheapest first (recommendation): (0) already-available filter: overlaps_nucleus == 1 and qv >= 20, no install. (1) ovrlpy: pip install, minutes, flags cells in vertically overlapping regions so they can be excluded or used as a sensitivity analysis. (2) ProSeg on SNU21 transcripts.parquet for an actual corrected count matrix (single binary, CPU only); crop to a region first if memory is tight. SPLIT is cheap in compute but needs reference plus all-cell matrix; Baysor last.

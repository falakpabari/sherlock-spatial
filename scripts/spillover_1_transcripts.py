"""Spillover step 1 (whole SNU21 section): stream transcripts.csv.gz, keep the panel genes, write the Baysor input parquet.
Columns: transcript_id, cell_id, overlaps_nucleus, feature_name, x_location, y_location, z_location, qv, prior.
prior = 1 + row index of the native cell in cells.csv.gz (0 = unassigned), so the prior segmentation is the native cell code (Baysor ':prior').
All qv are written (Baysor drops qv < 20 itself via --min-qv 20); later steps count qv >= 20 in the same row order.
Usage: python scripts/spillover_1_transcripts.py --transcripts transcripts.csv.gz --cells cells.csv.gz --panel-h5ad spatial_input_myeloid.h5ad --out transcripts.parquet"""
import argparse, time, json
import numpy as np, pandas as pd, anndata as ad
import pyarrow as pa, pyarrow.parquet as pq
ap = argparse.ArgumentParser(); ap.add_argument("--transcripts"); ap.add_argument("--cells"); ap.add_argument("--panel-h5ad"); ap.add_argument("--out"); a = ap.parse_args(); t0 = time.time()
genes = list(ad.read_h5ad(a.panel_h5ad, backed="r").var_names); gs = set(genes)
cells = pd.read_csv(a.cells, usecols=["cell_id"]); code = {c: i + 1 for i, c in enumerate(cells.cell_id)}
SCHEMA = pa.schema([("transcript_id", pa.int64()), ("cell_id", pa.string()), ("overlaps_nucleus", pa.int8()), ("feature_name", pa.string()), ("x_location", pa.float32()), ("y_location", pa.float32()),
                    ("z_location", pa.float32()), ("qv", pa.float32()), ("prior", pa.int32())])
writer = None; n_read = n_keep = n_unassigned = n_q20 = 0
for ch in pd.read_csv(a.transcripts, chunksize=2_000_000, usecols=["transcript_id", "cell_id", "overlaps_nucleus", "feature_name", "x_location", "y_location", "z_location", "qv"]):
    n_read += len(ch); n_unassigned += int((ch.cell_id == "UNASSIGNED").sum()); k = ch[ch.feature_name.isin(gs)].copy()
    k["prior"] = k.cell_id.map(code).fillna(0).astype("int32"); k["overlaps_nucleus"] = k.overlaps_nucleus.astype("int8")
    for c_ in ("x_location", "y_location", "z_location", "qv"): k[c_] = k[c_].astype("float32")
    k["cell_id"] = k.cell_id.astype(str); k["feature_name"] = k.feature_name.astype(str); n_keep += len(k); n_q20 += int((k.qv >= 20).sum())
    if writer is None: writer = pq.ParquetWriter(a.out, SCHEMA, compression="zstd")
    writer.write_table(pa.Table.from_pandas(k, schema=SCHEMA, preserve_index=False))
    if (n_read // 2_000_000) % 5 == 0: print(f"[{time.time()-t0:.0f}s] read {n_read}", flush=True)
writer.close()
info = dict(transcripts_in_file=n_read, unassigned_in_file=n_unassigned, panel_gene_transcripts=n_keep, panel_gene_transcripts_qv20=n_q20, panel_genes=len(genes), seconds=time.time() - t0)
json.dump(info, open(a.out + ".info.json", "w"), indent=1); print(info)

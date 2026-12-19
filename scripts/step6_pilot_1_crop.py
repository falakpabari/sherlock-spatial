"""Step 6 pilot (laptop; crop of SNU21, pilot only, not comparable to the SNU21 tables).
Stage 1: choose a centred square holding ~TARGET native cells of the SNU21 section, stream transcripts.csv.gz out of the tarball (never extracted) and write only the crop (parquet).
Note: the tarball cells table lists 651,590 cells for the whole slide, but only 95,174 of them are in transcripts.csv.gz (the SNU21 section); the square is chosen among those.
Usage: python scripts/step6_pilot_1_crop.py --tar SNU21.tar.gz --cells cells.csv.gz --nuc nucleus_boundaries.csv.gz --panel-h5ad spatial_input_myeloid.h5ad --out DIR --target 20000 --name crop20k"""
import argparse, subprocess, time, json
import numpy as np, pandas as pd, anndata as ad
import pyarrow as pa, pyarrow.parquet as pq
ap = argparse.ArgumentParser(); ap.add_argument("--tar"); ap.add_argument("--cells"); ap.add_argument("--nuc"); ap.add_argument("--panel-h5ad"); ap.add_argument("--out"); ap.add_argument("--target", type=int, default=100000); ap.add_argument("--name", default="crop")
a = ap.parse_args(); t0 = time.time()
genes = list(ad.read_h5ad(a.panel_h5ad, backed="r").var_names); gs = set(genes)
cmd = f"tar -xzOf {a.tar} SNU21/transcripts.csv.gz | gunzip -c"
def stream(cols, size): return pd.read_csv(subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE).stdout, chunksize=size, usecols=cols)
ids_sec = set(); n_unassigned = n_all = 0
for ch in stream(["cell_id"], 4_000_000):
    ids_sec.update(ch.cell_id.unique()); n_all += len(ch); n_unassigned += int((ch.cell_id == "UNASSIGNED").sum())
ids_sec.discard("UNASSIGNED"); print(f"[{time.time()-t0:.0f}s] section cells with transcripts: {len(ids_sec)}; unassigned transcripts {n_unassigned}/{n_all}", flush=True)
cells_all = pd.read_csv(a.cells); cells = cells_all[cells_all.cell_id.isin(ids_sec)].reset_index(drop=True)
x, y = cells.x_centroid.values, cells.y_centroid.values; cx, cy = np.median(x), np.median(y)
def n_in(h): return int(((np.abs(x - cx) <= h / 2) & (np.abs(y - cy) <= h / 2)).sum())
lo, hi = 100.0, 20000.0
for _ in range(40):
    mid = (lo + hi) / 2
    if n_in(mid) < a.target: lo = mid
    else: hi = mid
side = round(hi, 1); h = side / 2; x0, x1, y0, y1 = cx - h, cx + h, cy - h, cy + h
inc = (x >= x0) & (x <= x1) & (y >= y0) & (y <= y1); cc = cells[inc].copy(); cc.to_csv(f"{a.out}/{a.name}_cells.csv.gz", index=False)
ids = set(cc.cell_id); code = {c: i + 1 for i, c in enumerate(cc.cell_id)}
n_read = n_keep = 0; writer = None
SCHEMA = pa.schema([("transcript_id", pa.int64()), ("cell_id", pa.string()), ("overlaps_nucleus", pa.int8()), ("feature_name", pa.string()), ("x_location", pa.float32()), ("y_location", pa.float32()), ("z_location", pa.float32()), ("qv", pa.float32()), ("prior", pa.int32())])
for ch in stream(["transcript_id", "cell_id", "overlaps_nucleus", "feature_name", "x_location", "y_location", "z_location", "qv"], 2_000_000):
    n_read += len(ch)
    m = (ch.x_location >= x0) & (ch.x_location <= x1) & (ch.y_location >= y0) & (ch.y_location <= y1) & ch.feature_name.isin(gs)
    k = ch[m].copy(); k["prior"] = k.cell_id.map(code).fillna(0).astype("int32")   # prior segmentation: native cell code; 0 = unassigned or cell outside the crop
    for c_ in ("x_location", "y_location", "z_location", "qv"): k[c_] = k[c_].astype("float32")
    k["overlaps_nucleus"] = k.overlaps_nucleus.astype("int8"); k["cell_id"] = k.cell_id.astype(str); k["feature_name"] = k.feature_name.astype(str)
    t = pa.Table.from_pandas(k, schema=SCHEMA, preserve_index=False)
    if writer is None: writer = pq.ParquetWriter(f"{a.out}/{a.name}_transcripts.parquet", SCHEMA, compression="zstd")
    writer.write_table(t); n_keep += int(m.sum())
writer.close()
nb = pd.read_csv(a.nuc); nb = nb[nb.cell_id.isin(ids)]; nb.to_csv(f"{a.out}/{a.name}_nucleus_boundaries.csv.gz", index=False)
info = dict(center=[cx, cy], side_um=side, x=[x0, x1], y=[y0, y1], n_cells=int(inc.sum()), n_cells_section=len(cells), n_cells_slide_table=len(cells_all), n_transcripts_panel_genes_in_crop=n_keep,
            n_transcripts_file=n_read, n_transcripts_unassigned_file=n_unassigned, median_cell_area_um2=float(cc.cell_area.median()), median_radius_um=float(np.sqrt(cc.cell_area.median() / np.pi)),
            median_transcripts_per_cell=float(cc.transcript_counts.median()), n_nuclei_in_crop=int(nb.cell_id.nunique()), seconds=time.time() - t0)
json.dump(info, open(f"{a.out}/{a.name}_info.json", "w"), indent=1); print(info)

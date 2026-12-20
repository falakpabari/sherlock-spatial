"""Step 7 pilot, stage 1: read tables/table (AnnData in Zarr v3) of GBM-Space SpatialData zips (S-BIAD2898, 315-plex) WITHOUT extracting them, write one small h5ad-like pair of files per section:
<name>.counts.npz (scipy csr), <name>.obs.csv (all obs columns + index), <name>.var.csv. Needs zarr >= 3 (venv_z). Run with python -I.
Usage: python -I spillover_7_gbmspace_read.py --zips a.zip,b.zip --names AT10,AT4 --out DIR"""
import argparse, json, zipfile
import numpy as np, pandas as pd, scipy.sparse as sp, zarr
from zarr.storage import ZipStore
ap = argparse.ArgumentParser(); ap.add_argument("--zips"); ap.add_argument("--names"); ap.add_argument("--out"); ap.add_argument("--list-only", action="store_true"); a = ap.parse_args()
def col(g, k):
    n = g[k]
    if isinstance(n, zarr.Array): return n[...]
    if "categories" in n: cat = n["categories"][...]; codes = n["codes"][...]; return pd.Categorical.from_codes(codes, categories=cat)
    if "values" in n: return np.asarray(n["values"][...])
    raise ValueError(k)
for zp, nm in zip(a.zips.split(","), a.names.split(",")):
    root = zipfile.ZipFile(zp).namelist()[0].split("/")[0]; z = zarr.open_group(ZipStore(zp, mode="r"), path=root, mode="r"); print(nm, "top keys", list(z.keys()), flush=True); t = z["tables/table"]; print("table keys", list(t.keys()), dict(t.attrs), flush=True)
    obs = t["obs"]; print("obs _index", obs.attrs.get("_index"), "keys", list(obs.keys())[:30], flush=True)
    if a.list_only: continue
    idx = obs.attrs.get("_index", "_index"); D = {k: (pd.Series([str(x) for x in v]) if getattr(v, "dtype", None) is not None and v.dtype.kind == "T" else v) for k, v in ((k, col(obs, k)) for k in obs.keys() if k != idx)}; df = pd.DataFrame(D); df.index = pd.Index([str(x) for x in col(obs, idx)], name="cell"); df.to_csv(f"{a.out}/{nm}.obs.csv")
    var = t["var"]; vi = var.attrs.get("_index", "_index"); vn = np.array([str(x) for x in col(var, vi)]); pd.DataFrame(index=pd.Index(vn, name="gene")).to_csv(f"{a.out}/{nm}.var.csv")
    X = t["X"]
    if isinstance(X, zarr.Array): M = sp.csr_matrix(X[...])
    else: shp = tuple(X.attrs["shape"]); M = sp.csr_matrix((X["data"][...], X["indices"][...], X["indptr"][...]), shape=shp)
    sp.save_npz(f"{a.out}/{nm}.counts.npz", M); print(nm, "X", M.shape, "nnz", M.nnz, "genes", len(vn), "cells", len(df), "sum", float(M.sum()), flush=True)
    print(df.head(3).T.to_string(), flush=True); print(df.predicted_cell_type.value_counts().head(40).to_string() if "predicted_cell_type" in df else "no predicted_cell_type", flush=True)

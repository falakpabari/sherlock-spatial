"""Label-only inspection of an h5ad: prints shape, obs columns with category counts, var names, obsm keys, layers keys. Never reads X.
Usage: python3 -I scripts/inspect_h5ad_labels.py FILE.h5ad [OUT_PREFIX]   (OUT_PREFIX writes OUT_PREFIX_obs_summary.txt and OUT_PREFIX_genes.txt)"""
import sys, h5py, numpy as np, pandas as pd
f = h5py.File(sys.argv[1], "r"); out = []
def P(*a): s = " ".join(str(x) for x in a); print(s); out.append(s)
def col(g, k):
    c = g[k]
    if isinstance(c, h5py.Group):
        if "categories" in c: cats = np.array([x.decode() if isinstance(x, bytes) else x for x in c["categories"][:]], dtype=object); i = c["codes"][:]; return pd.Series(np.where(i >= 0, cats[np.maximum(i, 0)], None))
        return None
    return pd.Series(c[:])
obs = f["obs"]; idx = obs.attrs.get("_index", "_index"); n = len(obs[idx]); P("n_obs", n, "keys top-level", list(f.keys()))
P("obs columns", [k for k in obs.keys()]); P("obsm", list(f["obsm"].keys()) if "obsm" in f else None, "layers", list(f["layers"].keys()) if "layers" in f else None, "uns", list(f["uns"].keys()) if "uns" in f else None)
var = f["var"]; vidx = var.attrs.get("_index", "_index"); genes = [x.decode() if isinstance(x, bytes) else x for x in var[vidx][:]]; P("n_var", len(genes)); P("var columns", list(var.keys()))
for k in obs.keys():
    if k == idx: continue
    s = col(obs, k)
    if s is None: continue
    nu = s.nunique()
    if nu <= 60: P(f"--- {k} ({nu} levels)"); P(s.value_counts(dropna=False).to_string())
    else: P(f"--- {k}: {nu} distinct values; first", s.iloc[:5].tolist())
if len(sys.argv) > 2: open(sys.argv[2] + "_obs_summary.txt", "w").write("\n".join(out)); open(sys.argv[2] + "_genes.txt", "w").write("\n".join(genes))

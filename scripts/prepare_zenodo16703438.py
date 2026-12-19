"""Prepare step for the confirmatory test on Zenodo 16703438 (see docs/PREREGISTRATION_CONFIRMATORY.md). Reads processed_xenium_slides.h5ad, builds per-section Delaunay graphs (edges > 100 um removed),
neighbor-type counts for neuron cells, block holdouts, and log2(1+CP10K) expression of the neurons by recovering counts from X (layers['counts'] is identical to X and is already log1p-normalised; expm1(X) divided by the row minimum is integer to 1e-4) over the 366 panel genes. Writes prepared_neurons.npz next to the h5ad (not committed).
Usage: python3 -I scripts/prepare_zenodo16703438.py [DATA_DIR]   (default ~/Desktop/BMCS4480/sherlock-spatial-data/external/zenodo_16703438)"""
import sys, time, numpy as np, pandas as pd, scipy.sparse as sp, h5py
from pathlib import Path
from scipy.spatial import Delaunay
HERE = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(HERE))
from spatialkit.holdout import holdout_block
DD = Path(sys.argv[1]) if len(sys.argv) > 1 else Path.home() / "Desktop/BMCS4480/sherlock-spatial-data/external/zenodo_16703438"; H5 = DD / "processed_xenium_slides.h5ad"; CAP = 100.0
TYPES = ["OPC", "astrocyte", "excitatory neuron", "inhibitory neuron", "microglia", "oligodendrocyte", "vascular"]; FOCAL = ["excitatory neuron", "inhibitory neuron"]
MAP = {"Astrocytes": "astrocyte", "Oligodendrocytes": "oligodendrocyte", "OPC": "OPC", "Microglia": "microglia", "Endothelial": "vascular", "Pericytes": "vascular", "Vascular": "vascular"}
def coarse_of(c): return MAP.get(c, "excitatory neuron" if c.startswith("Ex") else "inhibitory neuron" if c.startswith("In") else None)
T0 = time.time()
def log(m): print(f"[{(time.time() - T0) / 60:.1f}min] {m}", flush=True)
import anndata as ad
a = ad.read_h5ad(H5, backed="r"); o = a.obs[["Donor", "Brain.Region", "metadata", "celltypes"]].copy().reset_index(drop=True); xy = np.asarray(a.obsm["spatial"], np.float64); genes = np.array(a.var_names); del a
cls = o.celltypes.astype(str).values; coarse = np.array([coarse_of(c) for c in cls], dtype=object); code = np.array([TYPES.index(t) if t else -1 for t in coarse]); K = len(TYPES)
reg = o["Brain.Region"].astype(str).values; sec = o.metadata.astype(str).values; don = o.Donor.astype(str).values
def adjacency(p):
    S = Delaunay(p).simplices; E = np.unique(np.sort(np.vstack([S[:, [0, 1]], S[:, [1, 2]], S[:, [0, 2]]]), 1), axis=0); E = E[np.linalg.norm(p[E[:, 0]] - p[E[:, 1]], axis=1) <= CAP]; n = len(p)
    A = sp.coo_matrix((np.ones(len(E)), (E[:, 0], E[:, 1])), shape=(n, n)).tocsr(); return ((A + A.T) > 0).astype(np.float32).tocsr()
parts = []
for s in sorted(set(sec)):
    m = np.where(sec == s)[0]
    if reg[m[0]] not in ("BA9", "BA17"): continue
    c = code[m]; foc = np.where(np.isin(c, [TYPES.index(t) for t in FOCAL]))[0]
    if len(foc) < 100: log(f"skip {s}: {len(foc)} neurons"); continue
    A = adjacency(xy[m]); O = sp.csr_matrix((np.ones((c >= 0).sum()), (np.where(c >= 0)[0], c[c >= 0])), shape=(len(m), K)); C = np.asarray((A[foc] @ O).todense()); N = C.sum(1)
    hold = np.stack([holdout_block(xy[m][foc], r, grid=5, fraction=0.2, seed=0) for r in range(5)], 1); ok = N >= 1
    parts.append(dict(row=m[foc][ok], section=np.full(ok.sum(), s), donor=np.full(ok.sum(), don[m[0]]), region=np.full(ok.sum(), reg[m[0]]), sup=cls[m][foc][ok], C=C[ok].astype(np.float32), hold=hold[ok]))
    log(f"{s}: {len(m)} cells, {len(foc)} neurons, {int(ok.sum())} with >=1 labelled neighbor")
d = {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}; order = np.argsort(d["row"], kind="stable"); d = {k: v[order] for k, v in d.items()}; rows = d["row"]; n = len(rows)
log(f"neurons kept {n}; reading counts")
f = h5py.File(H5, "r"); g = f["X"]; ip = g["indptr"][:]; X = np.zeros((n, len(genes)), np.float32); pos = {r: i for i, r in enumerate(rows)}; ng = len(genes)
B = 50000; bad = 0
for a0 in range(0, len(ip) - 1, B):
    a1 = min(a0 + B, len(ip) - 1); sel = rows[(rows >= a0) & (rows < a1)]
    if len(sel) == 0: continue
    lo, hi = ip[a0], ip[a1]; dat = g["data"][lo:hi].astype(np.float64); ind = g["indices"][lo:hi]; M = sp.csr_matrix((dat, ind, ip[a0:a1 + 1] - lo), shape=(a1 - a0, ng))[sel - a0].toarray()
    M = np.expm1(M) * (M > 0); un = np.where(M > 0, M, np.inf).min(1, keepdims=True); un[~np.isfinite(un)] = 1.0; M = M / un
    assert np.abs(M - np.round(M)).max() < 1e-2 and M.min() >= 0, "recovered counts are not integers"
    M = np.round(M); X[[pos[r] for r in sel]] = np.log1p(M / np.maximum(M.sum(1, keepdims=True), 1) * 1e4) / np.log(2)
log("expression done")
np.savez(DD / "prepared_neurons.npz", X=X, genes=genes, types=np.array(TYPES), **{k: v for k, v in d.items()})
log(f"saved {DD / 'prepared_neurons.npz'}")

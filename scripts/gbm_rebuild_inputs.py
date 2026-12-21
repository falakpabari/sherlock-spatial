"""Scratch rebuild of the 4480 GBM per-patient inputs from the extracted Xenium sections, with the logic of niche-project scripts/prepare_gbm.py (branch spatialkit-unify, imported UNCHANGED from a scratch clone).
Changes (all applied here, as patches of the imported module; prepare_gbm.py itself is not edited):
  C1 graphs: only the four graph settings that later steps read are built (delaunay_50, knn_10, radius_50 for the consensus composition; radius_75 for the noise ceiling); the other 10 settings are skipped (setting_names patched).
  C2 export_patients: load_scrna is replaced. The shared gene list is the committed niche-project notebook_data/snu21/genes.txt (asserted equal to the Xenium-panel order filter of prepare_gbm); the scRNA arrays (scrna_expr.npy, scrna_meta.csv) are NOT rebuilt (the scRNA matrix is not downloaded): the ORIGINAL files are copied from the original patient folder.
  C3 type_frequencies is not run (it needs the UCSC scRNA meta); the committed results/type_frequencies_raw.json is used downstream.
  C4 xenium_unlabeled_counts.npy and scale_counts.npz come from the removed scripts src/40_export_unlabeled_counts.py (commit 69be20f) and src/42_export_scale_graphs_patients.py (commit 411769d), ported verbatim as functions below (imports from niche.data instead of src/common).
Usage: python scripts/gbm_rebuild_inputs.py --np <niche-project clone> --root <out root> --orig <original patients dir> --steps prepare,graphs,consensus_niches,noise_ceiling,export_patients,export_context_inputs,unlabeled,scale"""
import argparse, os, sys, shutil, importlib.util, numpy as np, pandas as pd
ap = argparse.ArgumentParser(); ap.add_argument("--np", required=True); ap.add_argument("--root", required=True); ap.add_argument("--orig", required=True); ap.add_argument("--steps", required=True); a = ap.parse_args()
sys.path.insert(0, a.np)
spec = importlib.util.spec_from_file_location("prepare_gbm", os.path.join(a.np, "scripts/prepare_gbm.py")); pg = importlib.util.module_from_spec(spec); spec.loader.exec_module(pg)
from niche.data import load_config, setup, P, load_xenium
cfg = load_config(os.path.join(a.np, "config.yaml")); out = os.path.abspath(a.root); cfg["paths"]["root"] = out
# C1
NEEDED = ["delaunay_50", "knn_10", "radius_50", "radius_75"]
pg.setting_names = lambda cfg_: [n for n in ["radius_20", "radius_30", "radius_50", "radius_75", "radius_100", "knn_5", "knn_10", "knn_15", "knn_20", "knn_30", "delaunay_30", "delaunay_50", "delaunay_75", "delaunay_none"] if n in NEEDED]
# C2
COMMITTED = open(os.path.join(a.np, "notebook_data/snu21/genes.txt")).read().split("\n")
def load_scrna_copy(cfg_, ids, genes_x):
    pat = ids[0]; shared = [g for g in genes_x if g in set(COMMITTED)]; assert shared == COMMITTED, "committed gene list differs from the panel-order filter"
    m = pd.read_csv(os.path.join(a.orig, pat, "scrna_meta.csv")); meta = pd.DataFrame({"celltype": m.subtype.values, "Major.celltype": m.major_celltype.values, "ID1": m["sample"].values}, index=pd.Index(m.cell_id.values))
    Xs = np.load(os.path.join(a.orig, pat, "scrna_expr.npy")); print(pat, "scRNA COPIED from", os.path.join(a.orig, pat), Xs.shape, flush=True); return Xs, meta, shared
pg.load_scrna = load_scrna_copy

def unlabeled():   # src/40_export_unlabeled_counts.py (69be20f), body unchanged
    import scanpy as sc
    from scipy.spatial import Delaunay
    ctx = setup(cfg); types = [t for t in ctx["types"] if t != "unlabeled"]
    for pat, sec in {"SNU18": "S6", "SNU21": "SNU21", "SNU25": "S34", "SNU33": "SNU33"}.items():
        d = load_xenium(cfg, ctx, sec); sub = d["sub"]; ad = sc.read_h5ad(P(cfg, "intermediate", "h5ad", f"{sec}_{ctx['HD']}.h5ad")); pos = ad.obsm["spatial"].astype(np.float64); names = np.array(ad.obs_names)
        tri = Delaunay(pos); E = set()
        for s_ in tri.simplices:
            for u, v in ((s_[0], s_[1]), (s_[1], s_[2]), (s_[0], s_[2])): E.add((min(u, v), max(u, v)))
        E = np.array(sorted(E)); L = np.linalg.norm(pos[E[:, 0]] - pos[E[:, 1]], axis=1); E = E[L <= 50.0]
        major = pd.Series(ad.obs["major"].astype(str).values); tcode = np.array([types.index(t) if t in types else -1 for t in major]); cnt = np.zeros((len(names), len(types)), np.int16); unl = np.zeros(len(names), np.int16)
        for u, v in E:
            if tcode[v] >= 0: cnt[u, tcode[v]] += 1
            else: unl[u] += 1
            if tcode[u] >= 0: cnt[v, tcode[u]] += 1
            else: unl[v] += 1
        row = pd.Series(np.arange(len(names)), index=names)[sub.cell.values].values; o = os.path.join(out, "notebook_data/patients", pat); os.makedirs(o, exist_ok=True)
        ref = np.load(os.path.join(o, "xenium_neighbor_counts.npy")) if os.path.exists(os.path.join(o, "xenium_neighbor_counts.npy")) else None
        np.save(os.path.join(o, "xenium_unlabeled_counts.npy"), unl[row]); print(pat, "cells", len(row), "mean unlabeled neighbors %.3f" % unl[row].mean(), "labeled counts match export:", None if ref is None else bool((ref == cnt[row]).all()), flush=True)

def scale():   # src/42_export_scale_graphs_patients.py (411769d), body unchanged
    import scanpy as sc, scipy.sparse as sp
    from scipy.spatial import Delaunay, cKDTree
    ctx = setup(cfg); types = [t for t in ctx["types"] if t != "unlabeled"]
    for pat, sec in {"SNU18": "S6", "SNU25": "S34", "SNU33": "SNU33"}.items():
        ad = sc.read_h5ad(P(cfg, "intermediate", "h5ad", f"{sec}_{ctx['HD']}.h5ad")); pos = ad.obsm["spatial"].astype(np.float64); names = np.array(ad.obs_names); n = len(names)
        tcode = np.array([types.index(t) if t in types else -1 for t in ad.obs["major"].astype(str).values]); d = os.path.join(out, "notebook_data/patients", pat)
        ids = pd.read_csv(os.path.join(d, "xenium_meta.csv")).cell_id.values; target = pd.Series(np.arange(n), index=names)[ids].values
        tri = Delaunay(pos); E = set()
        for s_ in tri.simplices:
            for u, v in ((s_[0], s_[1]), (s_[1], s_[2]), (s_[0], s_[2])): E.add((min(u, v), max(u, v)))
        E = np.array(sorted(E)); L = np.linalg.norm(pos[E[:, 0]] - pos[E[:, 1]], axis=1); E = E[L <= 50.0]; A1 = sp.coo_matrix((np.ones(len(E)), (E[:, 0], E[:, 1])), shape=(n, n)); A1 = (A1 + A1.T).tocsr()
        A2 = ((A1 @ A1 + A1) > 0).astype(float).tolil(); A2.setdiag(0); A2 = A2.tocsr(); A2.eliminate_zeros()
        _, idx = cKDTree(pos).query(pos, k=31); rows = [r[r != i][:30] for i, r in enumerate(idx)]; K30 = sp.csr_matrix((np.ones(n * 30), np.concatenate(rows), np.arange(0, n * 30 + 1, 30)), shape=(n, n))
        o = {}
        for name, A in {"delaunay50": A1, "khop2": A2, "knn30": K30}.items():
            A = A.tocsr(); A.data[:] = 1; deg = np.diff(A.indptr); T = np.zeros((n, len(types)), np.int32)
            for t in range(len(types)): T[:, t] = np.asarray(A[:, np.where(tcode == t)[0]].sum(1)).ravel()
            o[name + "_counts"] = T[target].astype(np.int16); o[name + "_unlabeled"] = (deg - T.sum(1))[target].astype(np.int16); o[name + "_degree"] = deg[target].astype(np.int16)
            print(pat, name, "mean degree (all cells) %.3f sd %.3f" % (deg.mean(), deg.std()), flush=True)
        ref = np.load(os.path.join(d, "xenium_neighbor_counts.npy")); print(pat, "Delaunay-50 counts equal the earlier export:", bool((ref == o["delaunay50_counts"]).all()), flush=True)
        np.savez(os.path.join(d, "scale_counts.npz"), **o)

EXTRA = {"unlabeled": unlabeled, "scale": scale}
for name in a.steps.split(","):
    print("step", name, flush=True)
    if name in EXTRA: EXTRA[name]()
    else: pg.STEPS[name](cfg, out)
    if name == "export_patients":   # C2: scRNA files are the originals, copied byte for byte (the arrays written above are the same arrays; the copy keeps the files identical)
        for p in ["SNU18", "SNU21", "SNU25", "SNU33"]:
            for f in ("scrna_expr.npy", "scrna_meta.csv"): shutil.copyfile(os.path.join(a.orig, p, f), os.path.join(out, "notebook_data/patients", p, f))
print("REBUILD DONE", flush=True)

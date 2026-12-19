"""Followup stage C: why do within-donor cortex fractions exceed 1? Ceiling diagnostics on the 08_seaad neuron inputs (lowfrac controls, within-donor 5 block folds).
Ceiling only: no model fit. Writes results/pooled_probation/stage_d/ceiling_diagnosis.csv. Usage: SEAAD_H5AD=... python3 scripts/followup_c_diagnose.py"""
import os, sys, re, warnings, numpy as np, pandas as pd, scipy.sparse as sp, h5py
from pathlib import Path
from scipy.spatial import Delaunay
warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(HERE))
from spatialkit.holdout import holdout_block, tile_ids
from sherlock_spatial.ceiling_followup import ceiling_int
src = (HERE / "scripts/08_seaad.py").read_text()
# reuse the committed loader/builder/labeller verbatim (everything before the gene-set and evaluation code), without running the evaluation
head = src.split("def genesets(")[0].replace("args = ap.parse_args()", "args = ap.parse_args([])")
H5 = os.environ["SEAAD_H5AD"]; os.environ["SEAAD_H5AD"] = H5
G = {"__file__": str(HERE / "scripts/08_seaad.py"), "__name__": "seaad_head"}; exec(compile(head, "08_seaad_head", "exec"), G)
USE = set(G["donor"]); G["USE"] = USE; build, labels, genes = G["build"], G["labels"], G["genes"]
ref = pd.read_csv(HERE / "results/pooled_probation/stage_d/seaad_gene_sets_reference.csv"); GS = {"all140": np.ones(len(genes), bool), "ref_focal": np.isin(genes, ref[ref.set == "focal_markers"].gene), "ref_other": np.isin(genes, ref[ref.set == "other_markers"].gene)}
d = build("neurons"); pair, sup, pert = labels(d); lab = pert["lowfrac"]; use = lab != "drop"; names = sorted(set(lab[use]) - {"NTC"}); nl0 = len(names)
li_all = np.array([names.index(x) if x in names else (nl0 if x == "NTC" else -1) for x in lab]); Y = d["X"]; dons = sorted(set(d["donor"])); rows = []
for p in dons:
    sec = d["donor"] == p
    for rep in range(5):
        held = sec & d["hold"][:, rep] & use; lh = li_all[held]; cnt = np.bincount(lh, minlength=nl0 + 1); r = dict(donor=p, fold=rep, n_held_cells=int(held.sum()), n_held_ntc=int(cnt[nl0]), n_labels_supported=nl0)
        for tag, thr in (("min30", 30), ("min200", 200)):
            r[f"n_labels_{tag}"] = int((cnt[:nl0] >= thr).sum())
        kept = [i for i in range(nl0) if cnt[i] >= 30]; r["median_cells_per_kept_label_min30"] = float(np.median(cnt[kept])) if kept else np.nan; r["min_cells_label_min30"] = int(min(cnt[kept])) if kept else 0
        for tag, thr, nh in (("min30_h20", 30, 20), ("min30_h100", 30, 100), ("min200_h100", 200, 100)):
            kp = [i for i in range(nl0) if cnt[i] >= thr]
            if cnt[nl0] == 0 or len(kp) < 3: r[f"ceil_{tag}"] = np.nan; r[f"ceil_sqrt_{tag}"] = np.nan; continue
            remap = np.full(nl0 + 1, -1); remap[kp] = np.arange(len(kp)); remap[nl0] = len(kp); sel = remap[lh] >= 0
            c = ceiling_int(Y[held][sel].astype(np.float64), remap[lh][sel], len(kp), np.random.default_rng(rep + 7), GS, n_half=nh)
            for g, (s, q) in c.items(): r[f"ceil_{tag}_{g}"] = s; r[f"ceil_sqrt_{tag}_{g}"] = q
            r[f"ceil_{tag}"] = c["all140"][0]; r[f"ceil_sqrt_{tag}"] = c["all140"][1]
        rows.append(r)
    # pooled over the donor's 5 held-out blocks (= all labelled donor cells): same cells as an out-of-fold prediction stitched over the 5 folds
    m = sec & use; lh = li_all[m]; cnt = np.bincount(lh, minlength=nl0 + 1); kp = [i for i in range(nl0) if cnt[i] >= 200]
    r = dict(donor=p, fold="pooled5", n_held_cells=int(m.sum()), n_held_ntc=int(cnt[nl0]), n_labels_supported=nl0, n_labels_min30=int((cnt[:nl0] >= 30).sum()), n_labels_min200=len(kp))
    if cnt[nl0] and len(kp) >= 3:
        remap = np.full(nl0 + 1, -1); remap[kp] = np.arange(len(kp)); remap[nl0] = len(kp); sel = remap[lh] >= 0
        c = ceiling_int(Y[m][sel].astype(np.float64), remap[lh][sel], len(kp), np.random.default_rng(99), GS, n_half=50)
        for g, (s, q) in c.items(): r[f"ceil_pooled5_min200_h50_{g}"] = s; r[f"ceil_sqrt_pooled5_min200_h50_{g}"] = q
        r["ceil_min200_h100"] = c["all140"][0]; r["ceil_sqrt_min200_h100"] = c["all140"][1]
    rows.append(r); print("donor", p, flush=True)
R = pd.DataFrame(rows); R.to_csv(HERE / "results/pooled_probation/stage_d/ceiling_diagnosis.csv", index=False)
F = R[R.fold != "pooled5"]; P = R[R.fold == "pooled5"]
print(F[["n_held_cells", "n_held_ntc", "n_labels_min30", "n_labels_min200", "median_cells_per_kept_label_min30", "ceil_min30_h20", "ceil_min30_h100", "ceil_min200_h100", "ceil_sqrt_min30_h20"]].describe().round(3).to_string())
print(P[["n_held_cells", "n_labels_min200", "ceil_min200_h100", "ceil_sqrt_min200_h100"]].describe().round(3).to_string())

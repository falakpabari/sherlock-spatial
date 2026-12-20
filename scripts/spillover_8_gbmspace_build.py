"""Step 7 pilot, stage 2: build the F-suite input for GBM-Space (S-BIAD2898, 315-plex, 3 tumours: one section each) in the format of spatial_input_myeloid.h5ad, plus the gene-set JSON for rules A and B.
Cell types: predicted_cell_type (Tangram labels from the patient-matched snRNA reference, annotation_granular) mapped to the repo's design types through the snRNA obs hierarchy (label_map.csv from
GBM_space_snRNA.h5ad: cell_status, annotation_coarse, annotation_granular): Myeloid -> myeloid (FOCAL); malignant (cell_status Malignant) -> neoplastic; Astrocytes -> astrocyte; Lymphocytes -> lymphoid (this coarse class also holds dendritic cells,
as in the reference); Neurons (Exc/Inh) -> neurons; Oligodendrocytes -> oligodendrocyte; OPCs -> OPC; Vascular-associated -> vascular; Undefined and unmapped -> unlabeled (kept as graph nodes, not counted in compositions).
The reference has no granulocyte, neutrophil or mast-cell class, so the with/without-granulocyte focal split does not exist for this dataset.
Graph, composition, pair labels and controls as scripts/02_build_input.py (Delaunay-50 per section, annotated neighbors only, THR 0.10, 10 percent quantile per patient x celltype stratum with >= 20 cells; af is not available -> 'NA';
supported pair labels = >= 200 focal cells in >= 3 patients (here: all 3 tumours)). Patient = tumour.
Gene sets (docs/GENE_SETS.md): rules A and B of results/gene_sets_reference.csv (tissue gbm, xenium_window_exploratory reference) restricted to the 315 panel genes; genes not in the reference are excluded from the rule sets;
STOP RULE: a rule is used only if both its focal and its other side have >= 15 genes; 'all' (all panel genes) is always run. The authors' 63/285 split (intersected with the panel) is added as an extra set when both sides have >= 15 genes.
Usage: python scripts/spillover_8_gbmspace_build.py --dir DIR --names AT10,AT4,AT13 --label-map label_map.csv --out DIR"""
import argparse, json, sys
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad
HERE = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(HERE))
from spatialkit.graphs import build_graph
from spatialkit.composition import neighbor_composition
ap = argparse.ArgumentParser(); ap.add_argument("--dir"); ap.add_argument("--names"); ap.add_argument("--label-map"); ap.add_argument("--out"); a = ap.parse_args()
D = Path(a.dir); OUT = Path(a.out); names = a.names.split(","); lm = pd.read_csv(a.label_map)
def major_of(row):
    c, s = row.annotation_coarse, row.cell_status
    if s == "Malignant": return "neoplastic"
    return {"Myeloid": "myeloid", "Astrocytes": "astrocyte", "Lymphocytes": "lymphoid", "Neurons (Exc)": "neurons", "Neurons (Inh)": "neurons", "Oligodendrocytes": "oligodendrocyte", "OPCs": "OPC", "Vascular-associated": "vascular"}.get(c, "unlabeled")
lm["major"] = lm.apply(major_of, axis=1); g2m = dict(zip(lm.annotation_granular, lm.major)); g2m.update(dict(zip(lm.annotation_coarse, lm.major)))   # predicted_cell_type holds coarse-level labels in the Xenium tables
g2m.update({"Macrophages": "myeloid", "Microglia": "myeloid", "Monocytes": "myeloid", "Myeloid": "myeloid", "Dendritic cells": "lymphoid", "Endothelial": "vascular", "Pericytes": "vascular"}); print(lm.groupby("major").n.sum().to_string(), flush=True)
parts = []; Xs = []; genes0 = None
for nm in names:
    o = pd.read_csv(D / f"{nm}.obs.csv", index_col=0); v = pd.read_csv(D / f"{nm}.var.csv", index_col=0).index.astype(str).tolist(); X = sp.load_npz(D / f"{nm}.counts.npz").tocsr()
    genes0 = v if genes0 is None else genes0; assert v == genes0, "panel differs between sections"
    o["major"] = o.predicted_cell_type.astype(str).map(g2m).fillna("unlabeled"); o["celltype"] = o.predicted_cell_type.astype(str); o["patient"] = nm; o["section"] = nm; o["x"] = o.x_centroid; o["y"] = o.y_centroid; o["cell_id"] = o.index.astype(str)
    print(nm, "labels", o.celltype.value_counts().to_dict(), flush=True); print(nm, "cells", len(o), "median counts", float(o.transcript_counts.median()), "unmapped labels", sorted(set(o.celltype) - set(g2m))[:10], flush=True); parts.append(o); Xs.append(X)
genes = np.array(genes0); types = sorted(set(pd.concat(parts).major) - {"unlabeled"}); FOCAL = ["myeloid"]; non_my = [t for t in types if t not in FOCAL]; tix = {t: i for i, t in enumerate(types)}; nm_idx = [tix[t] for t in non_my]; THR = 0.10; QQ = 0.10; MIN_STRATUM = 20
def pair_label(r):
    pres = sorted([(r[i], non_my[i]) for i in range(len(non_my)) if r[i] >= THR], key=lambda z: -z[0])
    return "none" if not pres else pres[0][1] if len(pres) == 1 else "+".join(sorted([pres[0][1], pres[1][1]]))
dd = []; Fs = []; Xk = []
for o, X in zip(parts, Xs):
    xy = o[["x", "y"]].values; lab = np.array([tix.get(m, -1) for m in o.major]); A, _ = build_graph(xy, "delaunay_50"); my = np.where(o.major.isin(FOCAL).values)[0]
    F, deg = neighbor_composition(A, lab, len(types), cells=my, mode="exclude"); k = deg > 0; my = my[k]; F = F[k]
    d = o.iloc[my][["celltype", "major", "patient", "section", "x", "y", "cell_id"]].copy(); d["deg"] = deg[k]; d["af"] = "NA"; d.index = [f"{p}:{c}" for p, c in zip(d.patient, d.cell_id)]; dd.append(d); Fs.append(F); Xk.append(X[my])
    print(o.patient.iloc[0], "focal cells", int(o.major.isin(FOCAL).sum()), "with >=1 annotated neighbor", len(my), flush=True)
M = pd.concat(dd); F = np.vstack(Fs); X = sp.vstack(Xk).tocsr(); Fn = F[:, nm_idx]; M["nonmy_frac"] = Fn.sum(1); M["pair_label"] = [pair_label(r) for r in Fn]
cnt = M.groupby(["pair_label", "patient"]).size().unstack(1).fillna(0); supported = set(cnt.index[(cnt >= 200).sum(1) >= 3]) - {"none"}; M["label_supported"] = M.pair_label.isin(supported)
fcols = [f"f_{t}" for t in non_my]
for j, t in enumerate(non_my): M[f"f_{t}"] = Fn[:, j]
pm = M.groupby("patient")[fcols].mean(); M["dist_avg"] = np.abs(M[fcols].values - pm.loc[M.patient].values).sum(1); M["stratum"] = M.patient + "|" + M.af + "|" + M.celltype
def qf(g, col): return (g[col] <= np.quantile(g[col], QQ)) if len(g) >= MIN_STRATUM else pd.Series(False, index=g.index)
for name, col in (("lowfrac", "nonmy_frac"), ("avgcomp", "dist_avg")):
    M[f"ctrl_{name}"] = M.groupby("stratum", group_keys=False).apply(lambda g, c=col: qf(g, c)).reindex(M.index).values; M[f"pert_{name}"] = np.where(M[f"ctrl_{name}"], "NTC", np.where(M.label_supported, M.pair_label, "drop"))
M = M.drop(columns=["stratum"]); obs = M.drop(columns=["cell_id"]).copy(); obs["cell_id"] = M.cell_id.values
out = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes)); out.obsm["spatial"] = M[["x", "y"]].values; out.obsm["neighbor_fractions"] = F; out.uns["neighbor_types"] = np.array(types)
out.uns["description"] = "GBM-Space Xenium 315-plex, 3 tumours (AT10-BRA-5-FO-4, AT4-BRA-5-FO-2, AT13-BRA-3-FO-1); focal = myeloid (Tangram label hierarchy of the snRNA reference); exploratory"; out.write_h5ad(OUT / "input_gbmspace.h5ad", compression="gzip")
# gene sets
ref = pd.read_csv(HERE / "results/gene_sets_reference.csv"); ref = ref[ref.tissue == "gbm"].set_index("gene"); P = set(genes); sets = {"all": list(genes)}; rep = dict(panel_genes=len(genes), panel_in_reference=len(P & set(ref.index)), rules={})
for rule, col in (("A", "rule_a_threshold_set"), ("B", "rule_b_rank_set")):
    fo = sorted(P & set(ref.index[ref[col] == "focal"])); ot = sorted(P & set(ref.index[ref[col] == "other"])); ok = len(fo) >= 15 and len(ot) >= 15
    rep["rules"][rule] = dict(focal=len(fo), other=len(ot), neither=len(P & set(ref.index[ref[col] == "neither"])), used=ok)
    if ok: sets[f"focal_{rule}"] = fo; sets[f"other_{rule}"] = ot
a63 = sorted(P & set(pd.read_csv(HERE / "results/myeloid_state_63_genes.csv").gene)); a285 = sorted(P & set(pd.read_csv(HERE / "results/spillover_285_genes.csv").gene)); rep["authors"] = dict(focal_63=len(a63), other_285=len(a285), used=len(a63) >= 15 and len(a285) >= 15)
if rep["authors"]["used"]: sets["authors_63"] = a63; sets["authors_285"] = a285
json.dump(sets, open(OUT / "gene_sets_gbmspace.json", "w")); json.dump(rep, open(OUT / "gene_sets_report.json", "w"), indent=1); print(json.dumps(rep, indent=1))
summ = dict(cells=int(out.n_obs), per_tumour=M.patient.value_counts().to_dict(), supported_labels=sorted(supported), n_supported=len(supported), controls={k: int(M[k].sum()) for k in M.columns if k.startswith("ctrl_")},
            labels_lowfrac=M.groupby("patient").pert_lowfrac.value_counts().unstack(0).fillna(0).astype(int).to_dict(), types=types)
json.dump(summ, open(OUT / "build_summary.json", "w"), indent=1, default=str); print(json.dumps({k: summ[k] for k in ("cells", "per_tumour", "n_supported", "controls", "types")}, default=str)); print("DONE")

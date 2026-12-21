"""Breadth suite, direction B (cell from niche) fits for GBM (4480 Xenium, 4 patients, one section each; analysed before the preregistration, not independent): scripts/breadth_b_nsclc.py with the GBM loader (scripts/breadth_gbm_data.py), otherwise unchanged:
designs a, b, c, c_shuf; pair labels; lowfrac controls (strata patient x the authors' fine `celltype`, GBM_LABELS; `major` where a cell has none); ridge alpha 1.0; real data and permuted-expression null; within unit = 5 block folds per section; LOSO = leave one patient out, all cells of the held patient.
Focal cells = `major` in {myeloid, microglia} (results/breadth/gbm/focal_choice.json); both classes are made only of focal cells and have no column (9 non-focal neighbour columns). Expression log2(1 + CP10K) over the 347 genes.
Gene sets (reported, never a claim): all347 (primary), authors' myeloid-state 63 / other 285 (284 on the list), rule A and rule B of results/gene_sets_reference.csv (tissue gbm) where a side has >= 15 genes.
Also writes $GBM_CACHE/prepared_myeloid.npz (X, genes, donor, sup, C, hold, focal columns) for scripts/breadth_interaction_genes.py gbm.
Usage: GBM_PATIENTS=... GBM_LABELS=... GBM_CACHE=... python3 scripts/breadth_b_gbm.py"""
import sys, warnings, numpy as np, pandas as pd, scipy.sparse as sp
from pathlib import Path
from scipy.spatial import Delaunay
warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE / "scripts"))
from sherlock_spatial.models import design, pool_setup, pool_score, fold_score
from spatialkit.holdout import holdout_block
from breadth_gbm_data import load
import os
DS = "gbm"; OUT = HERE / "results/breadth" / DS / "raw"; OUT.mkdir(parents=True, exist_ok=True)
THR, Q, MIN_STRATUM, MIN_CELLS, MIN_DONORS, ALPHA, CAP = 0.10, 0.10, 20, 200, 3, 1.0, 100.0
import json
CH = json.load(open(HERE / "results/breadth" / DS / "focal_choice.json")); FL = CH["B_focal_labels"]
d = load(); d["X"] = (d["X"] / np.log(2)).tocsr()   # ln(1 + CP10K) -> log2
isf = np.isin(d["celltype"], FL); TYPES = list(d["types"]) + ["focal"]; K = len(TYPES); d["code"] = np.where(isf, K - 1, d["code"])
FOC = [K - 1] + [k for k in range(K - 1) if not (d["code"] == k).any()]
def adjacency(p):
    S = Delaunay(p).simplices; E = np.unique(np.sort(np.vstack([S[:, [0, 1]], S[:, [1, 2]], S[:, [0, 2]]]), 1), axis=0); E = E[np.linalg.norm(p[E[:, 0]] - p[E[:, 1]], axis=1) <= CAP]; n = len(p)
    A = sp.coo_matrix((np.ones(len(E)), (E[:, 0], E[:, 1])), shape=(n, n)).tocsr(); return ((A + A.T) > 0).astype(np.float32).tocsr()
parts = []; nfoc = {}
for s in sorted(set(d["section"])):
    m = np.where(d["section"] == s)[0]; c = d["code"][m]; foc = np.where(np.isin(d["celltype"][m], FL))[0]; p = d["patient"][m][0]; nfoc[p] = nfoc.get(p, 0) + len(foc)
    if len(foc) == 0: continue
    A = adjacency(d["xy"][m])   # unlabelled cells are not neighbours of any type
    lb = np.where(c >= 0)[0]; O = sp.csr_matrix((np.ones(len(lb)), (lb, c[lb])), shape=(len(m), K)); C = np.asarray((A[foc] @ O).todense()); ok = C.sum(1) >= 1
    hold = np.stack([holdout_block(d["xy"][m][foc], r, grid=5, fraction=0.2, seed=0) for r in range(5)], 1)
    parts.append(dict(row=m[foc][ok], C=C[ok], hold=hold[ok]))
rows_ = np.concatenate([x["row"] for x in parts]); C = np.concatenate([x["C"] for x in parts]); hold = np.concatenate([x["hold"] for x in parts]).astype(bool)
X = d["X"][rows_].toarray().astype(np.float32); donor = d["patient"][rows_]; sup = d["subtype"][rows_]; nf = [k for k in range(K) if k not in FOC]; non = [TYPES[k] for k in nf]; Fn = (C / C.sum(1, keepdims=True))[:, nf]
def pl(r):
    pres = sorted([(r[i], non[i]) for i in range(len(non)) if r[i] >= THR], key=lambda z: -z[0]); return "none" if not pres else pres[0][1] if len(pres) == 1 else "+".join(sorted([pres[0][1], pres[1][1]]))
pair = np.array([pl(r) for r in Fn]); cnt_ = pd.crosstab(pair, donor); supported = set(cnt_.index[(cnt_ >= MIN_CELLS).sum(1) >= MIN_DONORS]) - {"none"}
stratum = pd.Series(donor) + "|" + pd.Series(sup); s = pd.Series(Fn.sum(1)); thr = s.groupby(stratum.values).transform(lambda g: np.quantile(g, Q) if len(g) >= MIN_STRATUM else -np.inf)
lab = np.where((s <= thr).values, "NTC", np.where(np.isin(pair, list(supported)), pair, "drop")); use = lab != "drop"
names = sorted(set(lab[use]) - {"NTC"}); nl = len(names); idx = {n: i for i, n in enumerate(names)}; li = np.array([idx[x] if x in idx else (nl if x == "NTC" else -1) for x in lab])
dons = sorted(set(donor)); scored = [p for p in dons if nfoc[p] >= 100]
pd.DataFrame(cnt_).to_csv(OUT / "B_pair_counts.csv")
L = pd.crosstab(pd.Series(donor, name="donor"), pd.Series(lab, name="label")); L["focal_cells_with_labelled_neighbor"] = pd.Series(donor).value_counts(); L["scored_unit"] = L.index.isin(scored); L.to_csv(OUT / "B_labels.csv")
GS = {"all347": np.ones(X.shape[1], bool)}; gn = pd.Series(d["genes"]); g63 = set(pd.read_csv(HERE / "results/myeloid_state_63_genes.csv").gene); g285 = set(pd.read_csv(HERE / "results/spillover_285_genes.csv").gene)
GS["authors_focal"] = gn.isin(g63).values; GS["authors_other"] = gn.isin(g285).values
ref = pd.read_csv(HERE / "results/gene_sets_reference.csv"); ref = ref[ref.tissue == "gbm"].set_index("gene")
for col, tag in (("rule_a_threshold_set", "A"), ("rule_b_rank_set", "B")):
    for kind in ("focal", "other"):
        m = gn.map(ref[col]).eq(kind).values
        if m.sum() >= 15: GS[f"{tag}_{kind}"] = m   # stop rule: a side with fewer than 15 genes is not analysed
GC = Path(os.environ["GBM_CACHE"]); GC.mkdir(parents=True, exist_ok=True); np.savez(GC / "prepared_myeloid.npz", X=X, genes=np.array(d["genes"]), donor=donor, sup=sup, C=C, hold=hold, types=np.array(TYPES), foc=np.array(FOC))
print("gene sets:", {k: int(v.sum()) for k, v in GS.items()}); DES = ["a_additive", "b_squares", "c_squares_pairs", "c_shuf"]; Ds = {dn: design(Fn, dn) for dn in DES[:3]}; NB = Ds["b_squares"].shape[1] + 1
print(f"{DS}: {len(X)} focal cells with a labelled neighbour, {len(dons)} patients, {len(scored)} scored units, supported labels {sorted(supported)}, NTC {(lab == 'NTC').sum()}", flush=True)
def aug(M): return np.c_[np.ones(len(M)), M]
def solve(XtX, XtY): P = np.eye(XtX.shape[0]) * ALPHA; P[0, 0] = 0; return np.linalg.solve(XtX + P, XtY)
COLS = ["gene_set", "scope", "donor", "fold", "design", "n_labels", "r_contrast", "ceiling", "frac"]
for NULL in (False, True):
    rows = []; suff = {dn: {} for dn in DES}; XA = {}; YD = {}
    for k, p in enumerate(dons):
        ii = np.where((donor == p) & use)[0]; Xs = {dn: aug(Ds[dn][ii]) for dn in DES[:3]}; Xc = Xs["c_squares_pairs"].copy(); sh = np.random.default_rng(7000 + k).permutation(len(ii)); Xc[:, NB:] = Xc[sh][:, NB:]; Xs["c_shuf"] = Xc
        Yd = X[ii].astype(np.float64)
        if NULL: Yd = Yd[np.random.default_rng(9000 + k).permutation(len(ii))]
        XA[p] = (ii, Xs); YD[p] = Yd
        for dn in DES: suff[dn][p] = (Xs[dn].T @ Xs[dn], Xs[dn].T @ Yd)
    tot = {dn: (sum(v[0] for v in suff[dn].values()), sum(v[1] for v in suff[dn].values())) for dn in DES}
    def emit(scope, p, fold, S, res):
        for dn, o in res.items():
            for g in GS: rc = o[g][0]; cc = S["cl"][g][0]; rows.append(dict(gene_set=g, scope=scope, donor=p, fold=fold, design=dn, n_labels=S["nk"], r_contrast=rc, ceiling=cc, frac=rc / cc))
    for k, p in enumerate(dons):
        if p not in scored: continue
        ii, Xs = XA[p]; Ys = YD[p]; lw = li[ii]; holds = [hold[ii, r] for r in range(5)]; cnt = np.sum(holds, 0).astype(float); rs = np.random.default_rng(100 + k)
        Sp = pool_setup(Ys, lw, nl, cnt, GS, np.random.default_rng(1000 + k))
        if Sp is not None:
            for rep, h in enumerate(holds):
                if h.sum() == 0: continue
                tr = ~h; Pf = {}
                for dn in DES:
                    Xd = Xs[dn]
                    if dn == "c_shuf":
                        Xd = Xd.copy()
                        for m in (tr, h): ids = np.where(m)[0]; Xd[ids, NB:] = Xs["c_squares_pairs"][rs.permutation(ids)][:, NB:]
                    Pf[dn] = Xd[h] @ solve(Xd[tr].T @ Xd[tr], Xd[tr].T @ Ys[tr])
                fs = fold_score(Sp, Ys[h], lw[h], Pf, GS)
                if fs: emit("within", p, rep, Sp, fs[1])
        Sl = pool_setup(Ys, lw, nl, np.ones(len(ii)), GS, np.random.default_rng(5000 + k))
        if Sl is not None: emit("lodo", p, 0, Sl, pool_score(Sl, Ys, {dn: Xs[dn] @ solve(tot[dn][0] - suff[dn][p][0], tot[dn][1] - suff[dn][p][1]) for dn in DES}, np.ones(len(ii)), GS))
    pd.DataFrame(rows, columns=COLS).to_csv(OUT / f"B_{'null' if NULL else 'raw'}.csv", index=False); print(f"null={NULL}: {len(rows)} rows, units within {len({r['donor'] for r in rows if r['scope'] == 'within'})}, LOSO {len({r['donor'] for r in rows if r['scope'] == 'lodo'})}", flush=True)

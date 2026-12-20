"""Spillover F suite driver (generalisation of scripts/followup_g_gbm_controls.py: same folds, same ridge fits, same scorings, same null and shuffled-columns controls).
Input: one h5ad in the format of spatial_input_myeloid.h5ad (obs: patient, section, pert_<control>; obsm: spatial, neighbor_fractions; uns: neighbor_types).
Designs per fold: a additive, b +squares, c +squares+pairs, c_shuf (pair columns row-shuffled among training cells and, separately, among held-out cells; LOPO: within each patient), placebo.
Scorings: fold_own (fold r / ceiling of the fold's own held-out cells, 30-cell floor, 20 halves; sqrt ceiling), fold_pooled (fold r on pooled labels / pooled ceiling of the stitched held-out cells of the patient x seed,
200-cell floor, 50 halves; the ADOPTED within-patient score), lopo (whole held-out patient; only with --lopo and >= 2 patients).
expr: real, or null = expression rows permuted among the cells of each patient (fractions use the ceiling of the real data).
Gene sets: all348 / my63 / non285 (GBM) by default, or --gene-sets-json {name: [genes]} (genes absent from the panel are ignored).
Usage: python scripts/spillover_3_fsuite.py --input X.h5ad --out raw.csv [--label NAME] [--controls lowfrac,avgcomp] [--alpha 1.0] [--seeds 0,1,2] [--lopo] [--gene-sets-json F] [--patients P1,P2]"""
import sys, time, json, argparse, warnings, numpy as np, pandas as pd, anndata as ad
from pathlib import Path
from sklearn.linear_model import Ridge
warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(HERE))
from spatialkit.holdout import holdout_block
from sherlock_spatial.data import MYELOID_63, SPILLOVER_285, lcpm
from sherlock_spatial.models import design, pool_setup, pool_score, fold_score
ap = argparse.ArgumentParser(); ap.add_argument("--input"); ap.add_argument("--out"); ap.add_argument("--label", default=""); ap.add_argument("--controls", default="lowfrac,avgcomp"); ap.add_argument("--alpha", type=float, default=1.0)
ap.add_argument("--seeds", default="0,1,2"); ap.add_argument("--lopo", action="store_true"); ap.add_argument("--gene-sets-json", default=None); ap.add_argument("--patients", default=None)
ap.add_argument("--focal-types", default="myeloid,microglia", help="types excluded from the neighbor-fraction design (the focal types)"); a = ap.parse_args()
SEEDS = [int(s) for s in a.seeds.split(",")]; ALPHA = a.alpha; NT = tuple(a.focal_types.split(",")); DS = ["a_additive", "b_squares", "c_squares_pairs", "c_shuf", "placebo"]
A_all = ad.read_h5ad(a.input); genes = np.array(A_all.var_names); types = list(A_all.uns["neighbor_types"]); nm = [i for i, t in enumerate(types) if t not in NT]
if a.gene_sets_json: GSL = json.load(open(a.gene_sets_json)); GS = {k: np.isin(genes, v) for k, v in GSL.items()}
else:
    g63 = pd.read_csv(MYELOID_63)["gene"].tolist(); g285 = pd.read_csv(SPILLOVER_285)["gene"].tolist(); GS = {"all348": np.ones(len(genes), bool), "my63": np.isin(genes, g63), "non285": np.isin(genes, g285)}
GS = {k: v for k, v in GS.items() if v.sum() >= 2}; print({k: int(v.sum()) for k, v in GS.items()}, flush=True)
PATIENTS = a.patients.split(",") if a.patients else list(dict.fromkeys(A_all.obs["patient"].astype(str)))
rows = []; T0 = time.time()
for CTRL in a.controls.split(","):
    keepmask = (A_all.obs[f"pert_{CTRL}"] != "drop").values; A = A_all[keepmask]; lab = A.obs[f"pert_{CTRL}"].astype(str).values; Y = lcpm(A.X.toarray().astype(np.float64)); F = A.obsm["neighbor_fractions"][:, nm]
    pat = A.obs["patient"].astype(str).values; sec = A_all.obs["section"].astype(str).values; xy = A_all.obsm["spatial"]
    names = sorted(set(lab) - {"NTC"}); nl = len(names); mp = {n: i for i, n in enumerate(names)}; mp["NTC"] = nl; lint = np.array([mp[x] for x in lab])
    Yn = Y.copy()
    for k, p in enumerate(PATIENTS): ii = np.where(pat == p)[0]; Yn[ii] = Y[ii][np.random.default_rng(9000 + k).permutation(len(ii))]
    XC = design(F, "c_squares_pairs"); NB = 2 * F.shape[1]; XA = F; XB = design(F, "b_squares"); XD = {"a_additive": XA, "b_squares": XB, "c_squares_pairs": XC}
    XCS_full = XC.copy()
    for k, p in enumerate(PATIENTS): ii = np.where(pat == p)[0]; XCS_full[ii, NB:] = XC[ii][np.random.default_rng(7000 + k).permutation(len(ii))][:, NB:]
    def fit_pred(Yv, tr, te, rs, shuf_scope):
        out = {}
        for dn in DS:
            if dn == "placebo": ids = np.where(tr)[0]; Xtr = XA.copy(); Xtr[ids] = XA[rs.permutation(ids)]; Xte = XA
            elif dn == "c_shuf":
                if shuf_scope == "fold":
                    Xtr = XC.copy(); Xte = XC.copy()
                    for m_ in (tr, te): ids = np.where(m_)[0]; Xtr[ids, NB:] = XC[rs.permutation(ids)][:, NB:]; Xte[ids, NB:] = Xtr[ids, NB:]
                else: Xtr = Xte = XCS_full
            else: Xtr = Xte = XD[dn]
            out[dn] = Ridge(alpha=ALPHA).fit(Xtr[tr], Yv[tr]).predict(Xte[te])
        return out
    def emit(scope, variant, expr, p, seed, fold, S, res):
        for dn, o in res.items():
            for g in GS: rows.append(dict(matrix=a.label, control=CTRL, alpha=ALPHA, gene_set=g, scope=scope, variant=variant, expr=expr, patient=p, seed=seed, fold=fold, design=dn, n_labels=S["nk"], r_contrast=o[g][0], ceiling=S["cl"][g][0]))
    for p in PATIENTS:
        ii = np.where(pat == p)[0]
        for seed in SEEDS:
            holds = []
            for rep in range(5):
                ha = np.zeros(A_all.n_obs, bool)
                for s in sorted(set(sec[A_all.obs["patient"].astype(str).values == p])): ms = sec == s; ha[ms] = holdout_block(xy[ms], rep, grid=5, fraction=0.2, seed=seed)
                holds.append(ha[keepmask] & (pat == p))
            cnt = np.sum([h[ii] for h in holds], 0).astype(float); Sp = pool_setup(Y[ii], lint[ii], nl, cnt, GS, np.random.default_rng(1000 * seed + 17))
            for rep, h in enumerate(holds):
                tr = (pat == p) & ~h; he = np.where(h)[0]; one = np.ones(len(he)); rs = np.random.default_rng(500 + 10 * seed + rep)
                Sf = pool_setup(Y[he], lint[he], nl, one, GS, np.random.default_rng(rep + 1000 * seed), min_cells=30, n_half=20)
                for expr, Yv in (("real", Y), ("null", Yn)):
                    P = fit_pred(Yv, tr, h, rs, "fold")
                    if Sf is not None: emit("within", "fold_own", expr, p, seed, rep, Sf, pool_score(Sf, Yv[he], P, one, GS))
                    if Sp is not None:
                        fs = fold_score(Sp, Yv[he], lint[he], P, GS)
                        if fs: emit("within", "fold_pooled", expr, p, seed, rep, Sp, fs[1])
            print(f"[{time.time() - T0:.0f}s] {a.label} {CTRL} within {p} seed {seed}", flush=True)
    if a.lopo and len(PATIENTS) >= 2:
        for p in PATIENTS:
            te = pat == p; he = np.where(te)[0]; one = np.ones(len(he)); Sl = pool_setup(Y[he], lint[he], nl, one, GS, np.random.default_rng(7), min_cells=30, n_half=20); rs = np.random.default_rng(77)
            for expr, Yv in (("real", Y), ("null", Yn)):
                P = fit_pred(Yv, ~te, te, rs, "patient")
                if Sl is not None: emit("lopo", "lopo", expr, p, -1, 0, Sl, pool_score(Sl, Yv[he], P, one, GS))
            print(f"[{time.time() - T0:.0f}s] {a.label} {CTRL} lopo {p}", flush=True)
pd.DataFrame(rows).to_csv(a.out, index=False); print("DONE", time.time() - T0, flush=True)

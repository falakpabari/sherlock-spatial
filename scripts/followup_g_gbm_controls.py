"""GBM controls for the within-patient and leave-one-patient-out interaction gain, matched bound sqrt(2rho/(1+rho)). One process per (control, alpha): python3 scripts/followup_g_gbm_controls.py CONTROL ALPHA (needs SPATIAL_INPUT).
Per fold, designs a additive, b +squares, c +squares+pairs, c_shuf (c with the pairwise-product columns row-shuffled: permuted among training cells and, separately, among held-out cells; LOPO: within each patient), placebo (additive fitted on
neighbor fractions row-shuffled among training cells, predicted with the true fractions). Scorings (predictions never cross folds): fold_own = fold r / ceiling of the fold's own held-out cells (30-cell floor, 20 halves; the paper baseline);
fold_pooled = fold r on pooled labels / pooled ceiling (stitched held-out cells of the patient x seed, 200-cell floor, 50 halves); lopo = whole held-out patient (30-cell floor, 20 halves).
expr = real, or null = expression rows permuted among the cells of each patient (no real signal possible; fractions use the ceiling of the real data).
Writes results/gbm_controls/raw_<control>_a<alpha>.csv."""
import sys, time, warnings, numpy as np, pandas as pd, anndata as ad
from pathlib import Path
from sklearn.linear_model import Ridge
warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(HERE))
from spatialkit.holdout import holdout_block
from sherlock_spatial.data import INPUT, MYELOID_63, SPILLOVER_285, lcpm
from sherlock_spatial.models import design, pool_setup, pool_score, fold_score
CTRL, ALPHA = sys.argv[1], float(sys.argv[2]); SEEDS = [0, 1, 2]; PATIENTS = ["SNU21", "SNU18", "SNU25", "SNU33"]; NT = ("myeloid", "microglia"); DS = ["a_additive", "b_squares", "c_squares_pairs", "c_shuf", "placebo"]
A_all = ad.read_h5ad(INPUT); genes = np.array(A_all.var_names); types = list(A_all.uns["neighbor_types"]); nm = [i for i, t in enumerate(types) if t not in NT]
g63 = pd.read_csv(MYELOID_63)["gene"].tolist(); g285 = pd.read_csv(SPILLOVER_285)["gene"].tolist(); GS = {"all348": np.ones(len(genes), bool), "my63": np.isin(genes, g63), "non285": np.isin(genes, g285)}
keepmask = (A_all.obs[f"pert_{CTRL}"] != "drop").values; A = A_all[keepmask]; lab = A.obs[f"pert_{CTRL}"].astype(str).values; Y = lcpm(A.X.toarray().astype(np.float64)); F = A.obsm["neighbor_fractions"][:, nm]
pat = A.obs["patient"].astype(str).values; sec = A_all.obs["section"].astype(str).values; xy = A_all.obsm["spatial"]
names = sorted(set(lab) - {"NTC"}); nl = len(names); mp = {n: i for i, n in enumerate(names)}; mp["NTC"] = nl; lint = np.array([mp[x] for x in lab])
Yn = Y.copy()
for k, p in enumerate(PATIENTS): ii = np.where(pat == p)[0]; Yn[ii] = Y[ii][np.random.default_rng(9000 + k).permutation(len(ii))]
XC = design(F, "c_squares_pairs"); NB = 2 * F.shape[1]; XA = F; XB = design(F, "b_squares"); XD = {"a_additive": XA, "b_squares": XB, "c_squares_pairs": XC}
XCS_full = XC.copy()   # LOPO shuffled columns: product columns permuted within each patient
for k, p in enumerate(PATIENTS): ii = np.where(pat == p)[0]; XCS_full[ii, NB:] = XC[ii][np.random.default_rng(7000 + k).permutation(len(ii))][:, NB:]
rows = []; T0 = time.time()
def fit_pred(Yv, tr, te, rs, shuf_scope):
    out = {}
    for dn in DS:
        if dn == "placebo": X = XA.copy(); ids = np.where(tr)[0]; Xtr = X.copy(); Xtr[ids] = X[rs.permutation(ids)]; Xte = X
        elif dn == "c_shuf":
            if shuf_scope == "fold": Xtr = XC.copy(); Xte = XC.copy()
            for m in ((tr, te) if shuf_scope == "fold" else ()): ids = np.where(m)[0]; Xtr[ids, NB:] = XC[rs.permutation(ids)][:, NB:]; Xte[ids, NB:] = Xtr[ids, NB:]
            if shuf_scope != "fold": Xtr = Xte = XCS_full
        else: Xtr = Xte = XD[dn]
        out[dn] = Ridge(alpha=ALPHA).fit(Xtr[tr], Yv[tr]).predict(Xte[te])
    return out
def emit(scope, variant, expr, p, seed, fold, S, res):
    for dn, o in res.items():
        for g in GS: rows.append(dict(control=CTRL, alpha=ALPHA, gene_set=g, scope=scope, variant=variant, expr=expr, patient=p, seed=seed, fold=fold, design=dn, n_labels=S["nk"], r_contrast=o[g][0], ceiling=S["cl"][g][0]))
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
        print(f"[{time.time() - T0:.0f}s] {CTRL} a{ALPHA} within {p} seed {seed}", flush=True)
for p in PATIENTS:
    te = pat == p; he = np.where(te)[0]; one = np.ones(len(he)); Sl = pool_setup(Y[he], lint[he], nl, one, GS, np.random.default_rng(7), min_cells=30, n_half=20); rs = np.random.default_rng(77)
    for expr, Yv in (("real", Y), ("null", Yn)):
        P = fit_pred(Yv, ~te, te, rs, "patient")
        if Sl is not None: emit("lopo", "lopo", expr, p, -1, 0, Sl, pool_score(Sl, Yv[he], P, one, GS))
    print(f"[{time.time() - T0:.0f}s] {CTRL} a{ALPHA} lopo {p}", flush=True)
out = HERE / "results/gbm_controls"; out.mkdir(exist_ok=True); pd.DataFrame(rows).to_csv(out / f"raw_{CTRL}_a{ALPHA}.csv", index=False); print("DONE", flush=True)

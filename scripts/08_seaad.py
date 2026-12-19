"""The F items (scripts/05_f_items.py) on SEA-AD human MTG MERFISH: focal type neurons (excitatory + inhibitory) and microglia.
Mirrors scripts/05_f_items.py: ridge alpha 1.0; designs a additive / b +squares / c +squares +pairwise products of the non-focal neighbor-type fractions; labels = version-1 pair labels
(two most abundant non-focal neighbor types with fraction >= 0.10; supported = >= 200 cells in >= 3 donors) vs NTC controls (lowest 10 percent of non-focal fraction = lowfrac, or
closest 10 percent to the donor mean composition = avgcomp, within donor x supertype strata); effect = label mean minus NTC mean on held-out cells; contrast r (per-gene mean over labels subtracted);
score = r / ceiling, ceiling = sqrt(2 rho / (1 + rho)) (sherlock_spatial.models.ceiling_bound; rho = mean split-half r of the same metric on the same gene set, 50 halves). Patient -> donor.
Within donor: the 5 spatial-block holdouts (5x5 tiles, 20 percent, per section) are stitched into one out-of-fold prediction per labelled donor cell (several folds: averaged; never held: excluded); r and the ceiling are computed
on those pooled cells (labels with >= 200 cells; setting within_pooled = reported score, one per donor; setting within = per-fold r on the pooled labels / pooled ceiling, used for fold counts). Leave-one-donor-out: all cells of the held-out donor, labels with >= 200 cells. Expression: log1p(CP10K) over the 140 non-blank genes, rescaled to log2 (same as the suite up to the genes in the total).
Gene sets: data-driven marker sets (the GBM 63/285 split is a published panel annotation, not a rule; see docs/REPRODUCE.md).
Usage: SEAAD_H5AD=... python scripts/08_seaad.py [--focal neurons,microglia] [--quick]"""
import os, sys, time, argparse, warnings
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp, h5py
from scipy.spatial import Delaunay
warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(HERE))
from spatialkit.holdout import holdout_block
from sherlock_spatial.models import products, design, flat_r, cen, ceilings_int, pool_setup, pool_score, fold_score, write_coverage, N_HALF, MIN_POOL
ap = argparse.ArgumentParser(); ap.add_argument("--focal", default="neurons,microglia"); ap.add_argument("--quick", action="store_true"); ap.add_argument("--tau", type=float, default=0.3); ap.add_argument("--pooled", action="store_true", help="pooled out-of-fold scoring (on probation, not used by the paper); writes to results/pooled_probation"); args = ap.parse_args()
H5 = os.environ.get("SEAAD_H5AD", str(HERE / "data/seaad/SEAAD_MTG_MERFISH.2024-12-11.h5ad")); LOG = os.environ.get("PROGRESS_LOG")
CAP = 100.0; THR = 0.10; Q = 0.10; MIN_STRATUM = 20; MIN_HELD = 30; ALPHA = 1.0; MIN_CELLS, MIN_DONORS = 200, 3; LODO_MIN = 200
DESIGNS = ["a_additive", "b_squares", "c_squares_pairs"]; CONTROLS = ["lowfrac", "avgcomp"]; T0 = time.time()
def log(m):
    s = f"{time.strftime('%Y-%m-%d %H:%M:%S')} [{(time.time() - T0) / 60:.1f}min] {m}"; print(s, flush=True)
    if LOG: open(LOG, "a").write(s + "\n")

# ---------------- load
f = h5py.File(H5, "r")
def col(k):
    g = f["obs"][k]
    if isinstance(g, h5py.Group): c = np.array([x.decode() for x in g["categories"][:]], dtype=object); i = g["codes"][:]; return np.where(i >= 0, c[np.maximum(i, 0)], "")
    return g[:]
genes = np.array([x.decode() for x in f["var"]["_index"][:]]); keep = np.array([i for i, g in enumerate(genes) if "blank" not in g.lower()]); genes = genes[keep]
donor, section, cls, subcls, supert = col("Donor ID"), col("Section"), col("Class"), col("Subclass"), col("Supertype"); xy = f["obsm"]["X_spatial_raw"][:].astype(np.float64)
NAMES = {"Astrocyte": "astrocyte", "Oligodendrocyte": "oligodendrocyte", "OPC": "OPC", "Endothelial": "endothelial", "VLMC": "VLMC", "Microglia-PVM": "microglia"}
coarse = np.array([NAMES.get(s, "excitatory neuron" if "Glutamatergic" in c else "inhibitory neuron" if "GABAergic" in c else None) for s, c in zip(subcls, cls)], dtype=object)
TYPES = sorted(set(t for t in coarse if t)); K = len(TYPES); code = np.array([TYPES.index(t) if t else -1 for t in coarse])
X = np.zeros((len(donor), len(keep)), np.float32)
for a in range(0, len(donor), 100000):   # same recovery of cells stored as logs as the cortex run; then log1p(CP10K), natural log, converted to log2 below
    B = f["X"][a:a + 100000][:, keep].astype(np.float64); bad = np.abs(B - np.round(B)).max(1) > 1e-3
    if bad.any():
        E_ = np.exp2(B[bad]) - 1; unit = np.where(E_ > 1e-9, E_, np.inf).min(1, keepdims=True); R = E_ / unit; ok = np.abs(R - np.round(R)).max(1) < 0.05; assert ok.mean() > 0.999; B[bad] = np.round(R)
    X[a:a + len(B)] = np.log1p(B / np.maximum(B.sum(1, keepdims=True), 1) * 1e4) / np.log(2)
log(f"loaded {len(donor)} cells, {len(genes)} genes, types {TYPES}, {len(set(donor))} donors, {len(set(section))} sections")
mean_by_type = np.stack([X[code == k].mean(0) for k in range(K)])    # log2 scale

# ---------------- helpers
def adjacency(xyz):
    S = Delaunay(xyz).simplices; E = np.unique(np.sort(np.vstack([S[:, [0, 1]], S[:, [1, 2]], S[:, [0, 2]]]), 1), axis=0)
    E = E[np.linalg.norm(xyz[E[:, 0]] - xyz[E[:, 1]], axis=1) <= CAP]; n = len(xyz)
    A = sp.coo_matrix((np.ones(len(E)), (E[:, 0], E[:, 1])), shape=(n, n)).tocsr(); return ((A + A.T) > 0).astype(np.float32).tocsr()
def aug(X_): return np.c_[np.ones(len(X_)), X_]
def solve(XtX, XtY): P = np.eye(XtX.shape[0]) * ALPHA; P[0, 0] = 0; return np.linalg.solve(XtX + P, XtY)   # ridge with unpenalised intercept (= sklearn Ridge)
def onehot(l, nl): return sp.csr_matrix((np.ones(len(l)), (np.arange(len(l)), l)), shape=(len(l), nl))
def effects(Y, l, nl, ntc):   # rows = labels 0..nl-1, mean of label cells minus mean of NTC cells (label index ntc)
    O = onehot(l, nl + 1); M = np.asarray(O.T @ Y) / np.maximum(np.asarray(O.sum(0)).ravel(), 1)[:, None]; return M[:nl] - M[nl]
def ceilings(Yh, lh, nl, rng, GS): return {g: v[0] for g, v in ceilings_int(Yh, lh, nl, rng, GS, 20).items()}   # per-fold ceiling as submitted (20 halves) with the matched bound sqrt(2rho/(1+rho))

def build(focal_name):
    FT = ["excitatory neuron", "inhibitory neuron"] if focal_name == "neurons" else ["microglia"]; fi = [TYPES.index(t) for t in FT]; nf = [k for k in range(K) if k not in fi]; non = [TYPES[k] for k in nf]
    foc_all = np.isin(coarse, FT); secs = sorted(set(section)); parts = []; npre = 0
    for s in secs:
        m = np.where(section == s)[0]; foc = np.where(foc_all[m])[0]
        if donor[m][0] not in USE or len(foc) < 100: continue
        A = adjacency(xy[m]); c = code[m]; O = sp.csr_matrix((np.ones((c >= 0).sum()), (np.where(c >= 0)[0], c[c >= 0])), shape=(len(m), K))
        C = np.asarray((A[foc] @ O).todense()); N = C.sum(1); hold = np.stack([holdout_block(xy[m][foc], r, grid=5, fraction=0.2, seed=0) for r in range(5)], 1); ok = N >= 1; npre += len(foc)
        parts.append(dict(section=np.full(ok.sum(), s), donor=np.full(ok.sum(), donor[m][0]), sup=supert[m][foc][ok], C=C[ok], hold=hold[ok], X=X[m][foc][ok]))
    d = {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}; d["F"] = d["C"] / d["C"].sum(1, keepdims=True); d["Fn"] = d["F"][:, nf]; d["non"] = non; d["FT"] = FT; d["n_pre"] = npre; return d

def labels(d):
    Fn, non, don = d["Fn"], d["non"], d["donor"]
    def pl(r):
        pres = sorted([(r[i], non[i]) for i in range(len(non)) if r[i] >= THR], key=lambda z: -z[0]); return "none" if not pres else pres[0][1] if len(pres) == 1 else "+".join(sorted([pres[0][1], pres[1][1]]))
    pair = np.array([pl(r) for r in Fn]); cnt = pd.crosstab(pair, don); sup = set(cnt.index[(cnt >= MIN_CELLS).sum(1) >= MIN_DONORS]) - {"none"}
    stratum = pd.Series(don).astype(str) + "|" + pd.Series(d["sup"]).astype(str); dm = pd.DataFrame(Fn).groupby(don).transform("mean").values
    score = {"lowfrac": Fn.sum(1), "avgcomp": np.abs(Fn - dm).sum(1)}; out = {}
    for c, v in score.items():
        s = pd.Series(v); thr = s.groupby(stratum.values).transform(lambda g: np.quantile(g, Q) if len(g) >= MIN_STRATUM else -np.inf); ctrl = (s <= thr).values
        out[c] = np.where(ctrl, "NTC", np.where(np.isin(pair, list(sup)), pair, "drop"))
    return pair, sorted(sup), out

def genesets(focal_idx):
    fm = mean_by_type[focal_idx].max(0); om = np.delete(mean_by_type, focal_idx, 0).max(0); dlt = fm - om
    return {"all140": np.ones(len(genes), bool), "focal_markers": dlt >= args.tau, "other_markers": dlt <= -args.tau}, dlt

def evaluate(d, focal_name, GS, rows, covrows):
    dons = sorted(set(d["donor"])); Y = d["X"]; pair, sup, pert = labels(d); log(f"{focal_name}: {len(Y)} focal cells, {len(dons)} donors, supported labels {len(sup)}: {sup}")
    for ctrl in CONTROLS:
        lab = pert[ctrl]; use = lab != "drop"; names = sorted(set(lab[use]) - {"NTC"}); li = {n: i for i, n in enumerate(names)}; nl = len(names)
        li_all = np.array([li.get(x, nl) if x != "drop" else -1 for x in lab]); log(f"{focal_name} {ctrl}: NTC {int((lab=='NTC').sum())}, labelled {int((use & (lab!='NTC')).sum())}, labels {nl}")
        Ds = {dn: design(d["Fn"], dn) for dn in DESIGNS}
        suff = {}   # per donor sufficient stats for LODO
        for dn in DESIGNS:
            suff[dn] = {}
            for p in dons:
                m = (d["donor"] == p) & use; Xa = aug(Ds[dn][m]); suff[dn][p] = (Xa.T @ Xa, Xa.T @ Y[m].astype(np.float64))
        def lodo_score(held, train_stats, p, seed_):
            lh = li_all[held]; cnts = np.bincount(lh, minlength=nl + 1); kept = [i for i in range(nl) if cnts[i] >= LODO_MIN]
            if cnts[nl] == 0 or len(kept) < 3: return
            remap = np.full(nl + 1, -1); remap[kept] = np.arange(len(kept)); remap[nl] = len(kept); sel = remap[lh] >= 0; lr = remap[lh][sel]; nk = len(kept); Yh = Y[held][sel].astype(np.float64)
            Eo = effects(Yh, lr, nk, None); cl = ceilings_int(Yh, lr, nk, np.random.default_rng(5000 + seed_), GS)
            for dn in DESIGNS:
                B = solve(*train_stats[dn]); P = aug(Ds[dn][held][sel]) @ B; Ep = effects(P, lr, nk, None)
                for g, mk in GS.items():
                    rc = flat_r(cen(Ep[:, mk]), cen(Eo[:, mk])); rows.append(dict(focal=focal_name, control=ctrl, gene_set=g, n_genes=int(mk.sum()), design=dn, setting="lodo", donor=p, fold=0, n_labels=nk, r_contrast=rc, ceiling_contrast=cl[g][0], frac_contrast=rc / cl[g][0]))
        for k, p in enumerate(dons):
            sec_p = d["donor"] == p; ii = np.where(sec_p & use)[0]; Ys = Y[ii].astype(np.float64); lw = li_all[ii]; nrep = 1 if args.quick else 5
            holds = [d["hold"][ii, r] for r in range(nrep)]; cnt = np.sum(holds, 0).astype(float); S = pool_setup(Ys, lw, nl, cnt, GS, np.random.default_rng(1000 + k))
            covrows.append(dict(focal=focal_name, control=ctrl, donor=p, seed=0, n_labelled=len(ii), n_covered=int((cnt > 0).sum()), covered_frac=float((cnt > 0).mean()), mean_times_held=float(cnt[cnt > 0].mean()) if (cnt > 0).any() else float("nan")))
            if S is not None:
                for dn in DESIGNS:
                    Xa = aug(Ds[dn][ii]); Psum = np.zeros(Ys.shape)
                    for rep, h in enumerate(holds):
                        if h.sum() == 0: continue
                        tr = ~h; B = solve(Xa[tr].T @ Xa[tr], Xa[tr].T @ Ys[tr]); Pf = Xa[h] @ B; Psum[h] += Pf; fs = fold_score(S, Ys[h], lw[h], {"m": Pf}, GS, MIN_HELD)
                        if fs:
                            nk, o = fs
                            for g, mk in GS.items(): rc = o["m"][g][0]; cc = S["cl"][g][0]; rows.append(dict(focal=focal_name, control=ctrl, gene_set=g, n_genes=int(mk.sum()), design=dn, setting="within", donor=p, fold=rep, n_labels=nk, r_contrast=rc, ceiling_contrast=cc, frac_contrast=rc / cc))
                    o = pool_score(S, Ys, {"m": Psum}, cnt, GS)["m"]
                    for g, mk in GS.items(): rc = o[g][0]; cc = S["cl"][g][0]; rows.append(dict(focal=focal_name, control=ctrl, gene_set=g, n_genes=int(mk.sum()), design=dn, setting="within_pooled", donor=p, fold=-1, n_labels=S["nk"], r_contrast=rc, ceiling_contrast=cc, frac_contrast=rc / cc))
            ts = {dn: (sum(v[0] for q, v in suff[dn].items() if q != p), sum(v[1] for q, v in suff[dn].items() if q != p)) for dn in DESIGNS}
            lodo_score(sec_p & use, ts, p, k)
            if k % 5 == 4 or k == len(dons) - 1: log(f"{focal_name} {ctrl}: donor {k + 1}/{len(dons)} done")
            if args.quick and k >= 2: break

def evaluate_fold(d, focal_name, GS, rows, covrows):
    dons = sorted(set(d["donor"])); Y = d["X"]; pair, sup, pert = labels(d); log(f"{focal_name}: {len(Y)} focal cells, {len(dons)} donors, supported labels {len(sup)}: {sup}")
    for ctrl in CONTROLS:
        lab = pert[ctrl]; use = lab != "drop"; names = sorted(set(lab[use]) - {"NTC"}); li = {n: i for i, n in enumerate(names)}; nl = len(names)
        li_all = np.array([li.get(x, nl) if x != "drop" else -1 for x in lab]); log(f"{focal_name} {ctrl}: NTC {int((lab=='NTC').sum())}, labelled {int((use & (lab!='NTC')).sum())}, labels {nl}")
        Ds = {dn: design(d["Fn"], dn) for dn in DESIGNS}
        suff = {}   # per donor sufficient stats for LODO
        for dn in DESIGNS:
            suff[dn] = {}
            for p in dons:
                m = (d["donor"] == p) & use; Xa = aug(Ds[dn][m]); suff[dn][p] = (Xa.T @ Xa, Xa.T @ Y[m].astype(np.float64))
        def score(held, train_stats, setting, p, fold, seed_):
            lh = li_all[held]; cnts = np.bincount(lh, minlength=nl + 1)
            kept = [i for i in range(nl) if cnts[i] >= MIN_HELD]
            if cnts[nl] == 0 or len(kept) < 3: return
            remap = np.full(nl + 1, -1); remap[kept] = np.arange(len(kept)); remap[nl] = len(kept); sel = remap[lh] >= 0; lr = remap[lh][sel]; nk = len(kept); Yh = Y[held][sel].astype(np.float64)
            Eo = effects(Yh, lr, nk, None); cl = ceilings(Yh, lr, nk, np.random.default_rng(fold + 1000 * seed_ + 7 * (setting == "lodo")), GS)
            for dn in DESIGNS:
                B = solve(*train_stats[dn]); P = aug(Ds[dn][held][sel]) @ B; Ep = effects(P, lr, nk, None)
                for g, mk in GS.items():
                    rc = flat_r(cen(Ep[:, mk]), cen(Eo[:, mk])); rows.append(dict(focal=focal_name, control=ctrl, gene_set=g, n_genes=int(mk.sum()), design=dn, setting=setting, donor=p, fold=fold, n_labels=nk, r_contrast=rc, ceiling_contrast=cl[g], frac_contrast=rc / cl[g]))
        for k, p in enumerate(dons):
            sec_p = d["donor"] == p
            for rep in range(1 if args.quick else 5):
                held = sec_p & d["hold"][:, rep] & use; train = sec_p & ~d["hold"][:, rep] & use; ts = {}
                for dn in DESIGNS: Xa = aug(Ds[dn][train]); ts[dn] = (Xa.T @ Xa, Xa.T @ Y[train].astype(np.float64))
                score(held, ts, "within", p, rep, 0)
            ts = {dn: (sum(v[0] for q, v in suff[dn].items() if q != p), sum(v[1] for q, v in suff[dn].items() if q != p)) for dn in DESIGNS}
            score(sec_p & use, ts, "lodo", p, 0, 0)
            if k % 5 == 4 or k == len(dons) - 1: log(f"{focal_name} {ctrl}: donor {k + 1}/{len(dons)} done")
            if args.quick and k >= 2: break

USE = set(donor) if not args.quick else set(sorted(set(donor))[:4])
OUT = HERE / ("work/quick" if args.quick else "results/pooled_probation" if args.pooled else "results"); OUT.mkdir(parents=True, exist_ok=True); WORK = HERE / "work"; FIGD = HERE / ("work/quick" if args.quick else "work"); WORK.mkdir(exist_ok=True)
allrows, gsrows, covrows = [], [], []
for focal_name in args.focal.split(","):
    d = build(focal_name); FT = d["FT"]; GS, dlt = genesets([TYPES.index(t) for t in FT]); log(f"built {focal_name}: {d['n_pre']} focal cells before the >=1 labelled neighbor filter, {len(d['X'])} after, design types {d['non']}, gene sets " + ", ".join(f"{g}={int(m.sum())}" for g, m in GS.items()))
    for g, m in GS.items():
        if g != "all140": gsrows.append(dict(focal=focal_name, gene_set=g, n_genes=int(m.sum()), genes=" ".join(genes[m])))
    rows = []; (evaluate if args.pooled else evaluate_fold)(d, focal_name, GS, rows, covrows); R = pd.DataFrame(rows); allrows.append(R); log(f"{focal_name} evaluation done")
    del d
write_coverage(OUT / "ceiling_coverage.csv", "SEA-AD", covrows) if (args.pooled and not args.quick) else None
R = pd.concat(allrows); R.to_csv(WORK / "f_items_seaad_folds.csv", index=False); pd.DataFrame(gsrows).to_csv(OUT / "f_items_seaad_gene_sets.csv", index=False)

# ---------------- summary
srows, drows = [], []
for (focal, ctrl, g), dd in R.groupby(["focal", "control", "gene_set"]):
    PWt = dd[dd.setting == "within_pooled"].set_index(["donor", "design"]).frac_contrast.unstack("design") if args.pooled else None; L = dd[dd.setting == "lodo"].set_index(["donor", "design"]).frac_contrast.unstack("design")
    W = dd[dd.setting == "within"].groupby(["donor", "design", "fold"]).frac_contrast.mean().unstack("design") if (not args.pooled or len(PWt)) else PWt
    if PWt is None: PWt = W.groupby(level=0).mean()
    rc = (dd[dd.setting != "within"] if args.pooled else dd).groupby(["setting", "design"]).agg(r=("r_contrast", "mean"), c=("ceiling_contrast", "mean")); ng = int(dd.n_genes.iloc[0])
    for scope, T in (("within donor", W), ("LODO", L)):
        if not len(T): continue
        per = PWt if scope == "within donor" else T; nd = len(per); st = ("within_pooled" if args.pooled else "within") if scope == "within donor" else "lodo"
        for dn in DESIGNS:
            srows.append(dict(focal_type=focal, control=ctrl, gene_set=g, n_genes=ng, model=dn, scope=scope, frac_ceiling_mean=per[dn].mean(), frac_ceiling_sd_over_donors=per[dn].std(ddof=1), contrast_r_mean=rc.loc[(st, dn), "r"], ceiling_mean=rc.loc[(st, dn), "c"], n_donors=nd))
        for hi, lo, nm in (("c_squares_pairs", "b_squares", "gain: +sq+pairs minus +sq"), ("b_squares", "a_additive", "gain: +sq minus additive")):
            gain = per[hi] - per[lo]; sdw = (T[hi] - T[lo]).groupby(level=0).std(ddof=1).mean() if scope == "within donor" else np.nan; pf = int(((T[hi] - T[lo]) > 0).sum()) if scope == "within donor" else np.nan
            srows.append(dict(focal_type=focal, control=ctrl, gene_set=g, n_genes=ng, model=nm, scope=scope, gain_mean=gain.mean(), gain_sd_over_donors=gain.std(ddof=1), gain_sd_within_donor_folds=sdw, donors_positive=int((gain > 0).sum()), n_donors=nd, folds_positive=pf, n_folds=len(T) if scope == "within donor" else np.nan))
            for p, v in gain.items(): drows.append(dict(focal_type=focal, control=ctrl, gene_set=g, scope=scope, gain=nm, donor=p, value=v, fold_sd=(T[hi] - T[lo]).loc[p].std(ddof=1) if scope == "within donor" else np.nan))
S = pd.DataFrame(srows); S.to_csv(OUT / "f_items_seaad.csv", index=False); pd.DataFrame(drows).to_csv(WORK / "f_items_seaad_per_donor.csv", index=False)
log("summary written"); print(S[(S.control == "lowfrac")].round(4).to_string(), flush=True)

# ---------------- figures (one per focal type; panels within donor / LODO; mirrors figures/f_gain_within.png / f_gain_lopo.png; written to work/)
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 10}); D = pd.DataFrame(drows); gl = {"all140": "all 140 genes", "focal_markers": "focal-type markers", "other_markers": "other-type markers"}
for focal in D.focal_type.unique():
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.8)); gsn = [g for g in gl if g in set(D[D.focal_type == focal].gene_set)]
    for ax, scope in zip(axs, ("within donor", "LODO")):
        d_ = D[(D.focal_type == focal) & (D.control == "lowfrac") & (D.scope == scope) & (D.gain == "gain: +sq+pairs minus +sq")]; rng = np.random.default_rng(0)
        for j, g in enumerate(gsn):
            v = d_[d_.gene_set == g]; ax.bar(j, v.value.mean(), 0.6, yerr=v.value.std(ddof=1), capsize=4, color="#9ab6d6", edgecolor="k"); ax.scatter(j + rng.uniform(-0.18, 0.18, len(v)), v.value, s=14, c=np.where(v.value > 0, "#2a7d4f", "#b03a2e"), zorder=3, edgecolor="k", linewidth=0.3)
        lo_, hi_ = ax.get_ylim(); ax.set_ylim(lo_, hi_ + 0.18 * (hi_ - lo_))
        for j, g in enumerate(gsn): v = d_[d_.gene_set == g]; ax.text(j, 0.97, f"{int((v.value > 0).sum())}/{len(v)} donors > 0", ha="center", va="top", fontsize=9, transform=ax.get_xaxis_transform())
        ax.axhline(0, color="k", lw=1); ax.set_xticks(range(len(gsn))); ax.set_xticklabels([gl[g] + f"\n({int(S[(S.focal_type == focal) & (S.gene_set == g)].n_genes.iloc[0])} genes)" for g in gsn]); ax.set_ylabel("gain after squares: score(c) - score(b)\n(contrast r / ceiling; bar mean +- sd over donors, dots = donors)")
        ax.set_title(("Within donor (mean over 5 block folds)" if scope == "within donor" else "Leave-one-donor-out") + f", {focal} focal, lowfrac, ridge a=1" + ("  [LOW SIGNAL]" if focal == "microglia" else ""), fontsize=9, pad=8)
    fig.tight_layout(); fig.savefig(FIGD / f"f_gain_seaad_{focal}.png", dpi=150); plt.close(fig)
log("DONE")

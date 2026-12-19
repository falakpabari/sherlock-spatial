"""Followup stage D + E6: cortex suite exactly as preregistered (docs/PREREGISTRATION_CORTEX.md, commit ac7ec14). Neurons focal, designs a/b/c, ridge, contrast r.
Within donor: 5 block folds (seed 0); the five held-out blocks are stitched into one out-of-fold prediction per labelled donor cell (cells held in several folds: predictions averaged; cells
held in none: excluded), r and the ceiling computed on those same cells and labels (>= 200 cells per label, 50 half-splits, Spearman-Brown; sherlock_spatial/ceiling_followup.py), one score per donor.
LODO: held-out donor = one block, same ceiling. Runs: (lowfrac, alpha 1.0) primary; (avgcomp, 1.0) and (lowfrac, 0.1) sensitivity. Also per-gene held-out R2 delta (c minus b) for E6 on the primary run.
Stitched out-of-fold scoring is ON PROBATION and not used by the paper (see results/ceiling_change.md): outputs go to results/pooled_probation/followup_stageD/.
Usage: SEAAD_H5AD=... python3 scripts/followup_d_cortex.py"""
import os, sys, time, warnings, numpy as np, pandas as pd, scipy.sparse as sp
from pathlib import Path
warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(HERE))
from sherlock_spatial.ceiling_followup import ceiling_int
from sherlock_spatial.models import flat_r, cen, design
src = (HERE / "scripts/08_seaad.py").read_text(); head = src.split("def genesets(")[0].replace("args = ap.parse_args()", "args = ap.parse_args([])")
G = {"__file__": str(HERE / "scripts/08_seaad.py"), "__name__": "seaad_head"}; exec(compile(head, "08_seaad_head", "exec"), G); G["USE"] = set(G["donor"])
build, labels, genes, log = G["build"], G["labels"], G["genes"], G["log"]
ref = pd.read_csv(HERE / "results/pooled_probation/stage_d/seaad_gene_sets_reference.csv")
GS = {"all140": np.ones(len(genes), bool), "focal_markers": np.isin(genes, ref[ref.set == "focal_markers"].gene), "other_markers": np.isin(genes, ref[ref.set == "other_markers"].gene)}
MINC, NH = 200, 50; DESIGNS = ["a_additive", "b_squares", "c_squares_pairs"]; CEIL_DEF = "pooled out-of-fold (within) / held-out donor (LODO); >=200 cells per label; 50 half-splits; sqrt of Spearman-Brown reliability (matched bound)"
d = build("neurons"); pair, sup, pert = labels(d); Y = d["X"]; dons = sorted(set(d["donor"])); log(f"neurons {len(Y)} cells {len(dons)} donors")
def aug(X): return np.c_[np.ones(len(X)), X]
def solve(S, alpha): P = np.eye(S[0].shape[0]) * alpha; P[0, 0] = 0; return np.linalg.solve(S[0] + P, S[1])
def eff(Yv, l, nl):
    O = sp.csr_matrix((np.ones(len(l)), (np.arange(len(l)), l)), shape=(len(l), nl + 1)); M = np.asarray(O.T @ Yv) / np.maximum(np.asarray(O.sum(0)).ravel(), 1)[:, None]; return M[:nl] - M[nl]
def r2g(Yh, Pm): sst = ((Yh - Yh.mean(0)) ** 2).sum(0); return 1 - ((Yh - Pm) ** 2).sum(0) / np.maximum(sst, 1e-12)
def score(Yc, Pc, lc, nl0, rng):
    """Yc observed, Pc dict design->prediction on the same cells; lc int labels (0..nl0-1, NTC = nl0). Returns None or (n_labels, {design: {gs: r}}, {gs: ceiling})."""
    cnt = np.bincount(lc, minlength=nl0 + 1); kp = [i for i in range(nl0) if cnt[i] >= MINC]
    if cnt[nl0] == 0 or len(kp) < 3: return None
    rm = np.full(nl0 + 1, -1); rm[kp] = np.arange(len(kp)); rm[nl0] = len(kp); sel = rm[lc] >= 0; lr = rm[lc][sel]; nk = len(kp); Yd = Yc[sel].astype(np.float64); Eo = eff(Yd, lr, nk)
    cl = ceiling_int(Yd, lr, nk, rng, GS, n_half=NH); out = {dn: {} for dn in DESIGNS}
    for dn in DESIGNS:
        Ep = eff(Pc[dn][sel], lr, nk)
        for g, m in GS.items(): out[dn][g] = flat_r(cen(Ep[:, m]), cen(Eo[:, m]))
    return nk, out, {g: v[1] for g, v in cl.items()}   # v = (reliability, ceiling_bound): score ceiling = sqrt(Spearman-Brown), sherlock_spatial.models.ceiling_bound
(HERE / "results/pooled_probation/followup_stageD").mkdir(parents=True, exist_ok=True)
rows, g_rows, cov_rows = [], [], []
ONCE = os.environ.get("HELD_ONCE") == "1"; SUF = "_heldonce" if ONCE else ""   # post-hoc robustness: keep only cells held out in exactly one fold (no averaging of overlapping folds)
RUNS = [("lowfrac", 1.0, True)] if ONCE else [("lowfrac", 1.0, True), ("avgcomp", 1.0, False), ("lowfrac", 0.1, False)]
for ctrl, alpha, primary in RUNS:
    lab = pert[ctrl]; use = lab != "drop"; names = sorted(set(lab[use]) - {"NTC"}); nl0 = len(names); idx = {n: i for i, n in enumerate(names)}
    li = np.array([idx[x] if x in idx else (nl0 if x == "NTC" else -1) for x in lab]); Ds = {dn: design(d["Fn"], dn) for dn in DESIGNS}
    suff = {dn: {} for dn in DESIGNS}
    for dn in DESIGNS:
        for p in dons: m = (d["donor"] == p) & use; Xa = aug(Ds[dn][m]); suff[dn][p] = (Xa.T @ Xa, Xa.T @ Y[m].astype(np.float64))
    for k, p in enumerate(dons):
        sec_p = (d["donor"] == p) & use; ii = np.where(sec_p)[0]; Ys = Y[ii]
        # ---- within donor: stitched out-of-fold
        Ps = {dn: np.zeros((len(ii), len(genes))) for dn in DESIGNS}; cnt = np.zeros(len(ii)); dR = {dn: [] for dn in ("b_squares", "c_squares_pairs")}
        for rep in range(5):
            hl = d["hold"][ii, rep]; tr, he = ~hl, hl
            if he.sum() == 0: continue
            for dn in DESIGNS:
                Xa = aug(Ds[dn][ii]); B = solve((Xa[tr].T @ Xa[tr], Xa[tr].T @ Ys[tr].astype(np.float64)), alpha); Pf = Xa[he] @ B; Ps[dn][he] += Pf
                if primary and dn in dR: dR[dn].append(r2g(Ys[he].astype(np.float64), Pf))
            cnt[he] += 1
        cv = (cnt == 1) if ONCE else (cnt > 0); Pc = {dn: Ps[dn][cv] / cnt[cv][:, None] for dn in DESIGNS}; res = score(Ys[cv], Pc, li[ii][cv], nl0, np.random.default_rng(1000 + k))
        cov_rows.append(dict(control=ctrl, alpha=alpha, donor=p, n_labelled=len(ii), n_covered=int(cv.sum()), covered_frac=float(cv.mean()), mean_times_held=float(cnt[cv].mean())))
        if res:
            nk, out, cl = res
            for dn in DESIGNS:
                for g, m in GS.items(): rows.append(dict(focal="neurons", control=ctrl, alpha=alpha, gene_set=g, n_genes=int(m.sum()), design=dn, setting="within", donor=p, fold="pooled5", n_labels=nk, r_contrast=out[dn][g], ceiling_contrast=cl[g], frac_contrast=out[dn][g] / cl[g], ceiling_definition=CEIL_DEF))
        if primary:
            for fidx in range(len(dR["b_squares"])): pass
            Db = np.stack(dR["b_squares"]); Dc = np.stack(dR["c_squares_pairs"]); g_rows.append(dict(setting="within", donor=p, n_folds=len(Db), delta=(Dc - Db).mean(0), fold_deltas=(Dc - Db)))
        # ---- LODO
        ts = {dn: (sum(v[0] for q, v in suff[dn].items() if q != p), sum(v[1] for q, v in suff[dn].items() if q != p)) for dn in DESIGNS}
        Pl = {}
        for dn in DESIGNS: B = solve(ts[dn], alpha); Pl[dn] = aug(Ds[dn][ii]) @ B
        res = score(Ys, Pl, li[ii], nl0, np.random.default_rng(5000 + k))
        if res:
            nk, out, cl = res
            for dn in DESIGNS:
                for g, m in GS.items(): rows.append(dict(focal="neurons", control=ctrl, alpha=alpha, gene_set=g, n_genes=int(m.sum()), design=dn, setting="lodo", donor=p, fold=0, n_labels=nk, r_contrast=out[dn][g], ceiling_contrast=cl[g], frac_contrast=out[dn][g] / cl[g], ceiling_definition=CEIL_DEF))
        if primary: g_rows.append(dict(setting="lodo", donor=p, n_folds=1, delta=(r2g(Ys.astype(np.float64), Pl["c_squares_pairs"]) - r2g(Ys.astype(np.float64), Pl["b_squares"])), fold_deltas=None))
        if k % 5 == 4 or k == len(dons) - 1: log(f"{ctrl} alpha {alpha}: donor {k + 1}/{len(dons)}")
R = pd.DataFrame(rows); R.to_csv(HERE / f"results/pooled_probation/followup_stageD/f_items_seaad_followup_folds{SUF}.csv", index=False); pd.DataFrame(cov_rows).to_csv(HERE / f"results/pooled_probation/followup_stageD/holdout_coverage{SUF}.csv", index=False)
# ---- summary (columns of results/f_items_seaad.csv + alpha + ceiling_definition)
srows, drows = [], []
for (ctrl, alpha, g), dd in R.groupby(["control", "alpha", "gene_set"]):
    ng = int(dd.n_genes.iloc[0])
    for scope, st in (("within donor", "within"), ("LODO", "lodo")):
        T = dd[dd.setting == st].pivot_table(index="donor", columns="design", values="frac_contrast"); rr = dd[dd.setting == st].groupby("design")[["r_contrast", "ceiling_contrast"]].mean(); nd = len(T)
        for dn in DESIGNS: srows.append(dict(focal_type="neurons", control=ctrl, alpha=alpha, gene_set=g, n_genes=ng, model=dn, scope=scope, frac_ceiling_mean=T[dn].mean(), frac_ceiling_sd_over_donors=T[dn].std(ddof=1), contrast_r_mean=rr.loc[dn, "r_contrast"], ceiling_mean=rr.loc[dn, "ceiling_contrast"], n_donors=nd, ceiling_definition=CEIL_DEF))
        for hi, lo, nm in (("c_squares_pairs", "b_squares", "gain: +sq+pairs minus +sq"), ("b_squares", "a_additive", "gain: +sq minus additive")):
            gain = T[hi] - T[lo]; srows.append(dict(focal_type="neurons", control=ctrl, alpha=alpha, gene_set=g, n_genes=ng, model=nm, scope=scope, gain_mean=gain.mean(), gain_sd_over_donors=gain.std(ddof=1), donors_positive=int((gain > 0).sum()), n_donors=nd, ceiling_definition=CEIL_DEF))
            for p, v in gain.items(): drows.append(dict(control=ctrl, alpha=alpha, gene_set=g, scope=scope, gain=nm, donor=p, value=v))
S = pd.DataFrame(srows); S.to_csv(HERE / f"results/pooled_probation/followup_stageD/f_items_seaad_followup{SUF}.csv", index=False); pd.DataFrame(drows).to_csv(HERE / f"results/pooled_probation/followup_stageD/f_items_seaad_followup_per_donor{SUF}.csv", index=False)
# ---- E6 interaction genes
cls = {r.gene: r.set for r in ref.itertuples()}; E = []
for st in ("within", "lodo"):
    D_ = np.stack([r["delta"] for r in g_rows if r["setting"] == st]); E.append(pd.DataFrame({"gene": genes, f"delta_r2_{st}_mean": D_.mean(0), f"delta_r2_{st}_sd_over_donors": D_.std(0, ddof=1), f"donors_positive_{st}": (D_ > 0).sum(0)}).set_index("gene"))
    if st == "within":
        F_ = np.concatenate([r["fold_deltas"] for r in g_rows if r["setting"] == "within"]); E[-1]["delta_r2_within_sd_over_donor_folds"] = F_.std(0, ddof=1); E[-1]["n_donor_folds"] = len(F_)
IG = pd.concat(E, axis=1).reset_index(); IG["marker_class"] = IG.gene.map(lambda g: {"focal_markers": "focal marker", "other_markers": "other-type marker"}.get(cls.get(g), "neither"))
IG = IG.sort_values("delta_r2_within_mean", ascending=False).reset_index(drop=True); IG["rank_within"] = np.arange(1, len(IG) + 1); IG["rank_lodo"] = IG.delta_r2_lodo_mean.rank(ascending=False).astype(int); IG.to_csv(HERE / f"results/pooled_probation/followup_stageD/interaction_genes_cortex{SUF}.csv", index=False)
log("DONE"); print(S[(S.control == "lowfrac") & (S.alpha == 1.0)].round(4).to_string())

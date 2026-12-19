"""Within-donor design options for cortex neurons (lowfrac, ridge alpha 1.0, 27 donors, 5 block folds, seed 0), every option scored PER FOLD on that fold's held-out cells (predictions never cross folds); matched bound ceiling sqrt(2rho/(1+rho)).
Options: base = 5x5 tile grid, 30-cell label floor, 20 half-splits, each fold's own ceiling (the paper baseline, as submitted with the matched bound);
  0 = base predictions scored against the POOLED ceiling (ceiling from the stitched held-out cells of the donor, 200-cell floor, 50 half-splits; fold r on pooled labels with >= 30 fold cells) = the provisional primary candidate;
  a = 3x3 tile grid (20 percent held out); b = 200-cell floor per label (folds that fail dropped); c = 100 half-splits; and the combinations ab, ac, bc, abc (own ceiling).
Metrics: placebo = additive model fitted with neighbor fractions row-shuffled among training cells (fraction of ceiling); additive fraction; permuted-expression control (expression rows permuted among the cells of each donor: no real signal possible)
raw r per model and gain after squares; usable donors/folds; the real +pairs gain is tabulated but NOT used to choose.
PRE-STATED THRESHOLDS (set before computing): (i) |mean placebo fraction| < 0.05; (ii) mean additive fraction over donors < 1; (iii) [replaced 2026-12-18 by the owner after the GBM null gains were seen negative: positive null gain must not exceed +0.005, negative is fine] permuted control: mean null gain after squares (fraction) <= +0.005 and |mean r| < 0.02 for each model.
Choice rule: among options meeting (i)-(iii), the one with the most usable folds; option 0 is adopted only if it passes (i)-(iii) here AND the permuted control is also ~0 for GBM (results/permuted_control.csv).
Usage: SEAAD_H5AD=... python3 scripts/followup_f_within_design.py"""
import os, sys, numpy as np, pandas as pd, warnings
from pathlib import Path
warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(HERE))
from sherlock_spatial.models import design, pool_setup, pool_score, fold_score
src = (HERE / "scripts/08_seaad.py").read_text(); head0 = src.split("def genesets(")[0].replace("args = ap.parse_args()", "args = ap.parse_args([])"); assert "grid=5, fraction=0.2" in head0
CTRL, ALPHA = "lowfrac", 1.0; DS = ["a_additive", "b_squares", "c_squares_pairs", "placebo"]; rows = []
def aug(X): return np.c_[np.ones(len(X)), X]
def solve(XtX, XtY): P = np.eye(XtX.shape[0]) * ALPHA; P[0, 0] = 0; return np.linalg.solve(XtX + P, XtY)
CFG = {"f30_h20": (30, 20), "f200_h20": (200, 20), "f30_h100": (30, 100), "f200_h100": (200, 100)}
for GRID in (5, 3):
    G = {"__file__": str(HERE / "scripts/08_seaad.py"), "__name__": "seaad_head", "GRID": GRID}; exec(compile(head0.replace("grid=5, fraction=0.2", "grid=GRID, fraction=0.2"), "08_head", "exec"), G); G["USE"] = set(G["donor"])
    d = G["build"]("neurons"); pair, sup, pert = G["labels"](d); Y = d["X"]; dons = sorted(set(d["donor"])); lab = pert[CTRL]; use = lab != "drop"
    names = sorted(set(lab[use]) - {"NTC"}); nl = len(names); idx = {n: i for i, n in enumerate(names)}; li = np.array([idx[x] if x in idx else (nl if x == "NTC" else -1) for x in lab])
    Ds = {dn: design(d["Fn"], dn) for dn in DS[:3]}; GS = {"all140": np.ones(Y.shape[1], bool)}
    for k, p in enumerate(dons):
        ii = np.where((d["donor"] == p) & use)[0]; Ys = Y[ii].astype(np.float64); lw = li[ii]; Yn = Ys[np.random.default_rng(9000 + k).permutation(len(ii))]; holds = [d["hold"][ii, r] for r in range(5)]; cnt = np.sum(holds, 0).astype(float)
        Xs = {dn: aug(Ds[dn][ii]) for dn in DS[:3]}; rs = np.random.default_rng(100 + k)
        Sp = pool_setup(Ys, lw, nl, cnt, GS, np.random.default_rng(1000 + k)) if GRID == 5 else None
        for rep, h in enumerate(holds):
            if h.sum() == 0: continue
            tr = ~h; Pr, Pn = {}, {}
            for dn in DS:
                X = Xs["a_additive"] if dn == "placebo" else Xs[dn]; Xt = X.copy()
                if dn == "placebo": ids = np.where(tr)[0]; Xt[ids, 1:] = X[rs.permutation(ids), 1:]
                for Yv, P in ((Ys, Pr), (Yn, Pn)): B = solve(Xt[tr].T @ Xt[tr], Xt[tr].T @ Yv[tr]); P[dn] = X[h] @ B
            nh_ = int(h.sum()); one = np.ones(nh_)
            for cn, (floor, nhalf) in CFG.items():
                Sf = pool_setup(Ys[h], lw[h], nl, one, GS, np.random.default_rng(2000 + 10 * k + rep), min_cells=floor, n_half=nhalf)
                if Sf is None: continue
                a_, b_ = pool_score(Sf, Ys[h], Pr, one, GS), pool_score(Sf, Yn[h], Pn, one, GS)
                for dn in DS: rows.append(dict(grid=GRID, config=cn, donor=p, fold=rep, design=dn, r_real=a_[dn]["all140"][0], r_null=b_[dn]["all140"][0], ceiling=Sf["cl"]["all140"][0], n_labels=Sf["nk"]))
            if Sp is not None:
                fa, fb = fold_score(Sp, Ys[h], lw[h], Pr, GS), fold_score(Sp, Yn[h], lw[h], Pn, GS)
                if fa and fb:
                    for dn in DS: rows.append(dict(grid=GRID, config="pooledceil", donor=p, fold=rep, design=dn, r_real=fa[1][dn]["all140"][0], r_null=fb[1][dn]["all140"][0], ceiling=Sp["cl"]["all140"][0], n_labels=fa[0]))
        if k % 9 == 8: print("grid", GRID, "donor", k + 1, flush=True)
    del d, Y, G
R = pd.DataFrame(rows); R["frac_real"] = R.r_real / R.ceiling; R["frac_null"] = R.r_null / R.ceiling
OPT = [("base", 5, "f30_h20"), ("0 pooled ceiling", 5, "pooledceil"), ("a grid3", 3, "f30_h20"), ("b floor200", 5, "f200_h20"), ("c halves100", 5, "f30_h100"), ("a+b", 3, "f200_h20"), ("a+c", 3, "f30_h100"), ("b+c", 5, "f200_h100"), ("a+b+c", 3, "f200_h100")]
out = []
for name, grid, cfg in OPT:
    x = R[(R.grid == grid) & (R.config == cfg)]; W = x.pivot_table(index=["donor", "fold"], columns="design", values=["frac_real", "frac_null", "r_null"]); D = W.groupby(level=0).mean()
    o = dict(option=name, grid=f"{grid}x{grid}", floor=("pooled 200" if cfg == "pooledceil" else int(cfg.split("_")[0][1:])), half_splits=("50 (pooled)" if cfg == "pooledceil" else int(cfg.split("_h")[1])), usable_folds=len(W), usable_donors=len(D), folds_per_donor_min=int(W.groupby(level=0).size().min()),
             dropped_folds_per_donor_mean=5 - len(W) / 27, dropped_folds_per_donor_max=int(5 - W.groupby(level=0).size().reindex(sorted(set(R.donor)), fill_value=0).min()))
    o["placebo_frac_mean"] = D[("frac_real", "placebo")].mean(); o["additive_frac_mean"] = D[("frac_real", "a_additive")].mean(); o["additive_frac_max_donor"] = D[("frac_real", "a_additive")].max(); o["b_frac_mean"] = D[("frac_real", "b_squares")].mean(); o["c_frac_mean"] = D[("frac_real", "c_squares_pairs")].mean()
    for dn, t in (("a_additive", "null_r_additive"), ("b_squares", "null_r_squares"), ("c_squares_pairs", "null_r_pairs")): o[t] = D[("r_null", dn)].mean()
    gn = D[("frac_null", "c_squares_pairs")] - D[("frac_null", "b_squares")]; o["null_gain_frac_mean"] = gn.mean(); o["null_gain_donors_positive"] = int((gn > 0).sum())
    gr = D[("frac_real", "c_squares_pairs")] - D[("frac_real", "b_squares")]; o["real_gain_mean_NOT_USED"] = gr.mean(); o["real_gain_sd"] = gr.std(ddof=1); o["real_gain_donors_positive"] = int((gr > 0).sum())
    o["pass_i_placebo"] = abs(o["placebo_frac_mean"]) < 0.05; o["pass_ii_additive_lt1"] = o["additive_frac_mean"] < 1; o["pass_iii_null"] = o["null_gain_frac_mean"] <= 0.005 and max(abs(o["null_r_additive"]), abs(o["null_r_squares"]), abs(o["null_r_pairs"])) < 0.02
    o["passes_all"] = bool(o["pass_i_placebo"] and o["pass_ii_additive_lt1"] and o["pass_iii_null"]); out.append(o)
T = pd.DataFrame(out); T.to_csv(HERE / "results/cortex_within_design.csv", index=False); R.to_csv(HERE / "work/cortex_within_design_raw.csv", index=False) if (HERE / "work").exists() else None
pd.set_option("display.width", 300); print(T.round(4).T.to_string())

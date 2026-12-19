"""Paper step 3: cortex EXPLORATORY rerun (neurons, all 27 donors) with the matched ceiling (sherlock_spatial.models) and the reference gene sets of results/gene_sets_reference.csv (cortex rows).
One process per (control, alpha): python3 scripts/followup_e_cortex_exploratory.py CONTROL ALPHA   (needs SEAAD_H5AD); a third argument `null` permutes the expression rows within each donor (leakage control, writes null_*.csv).  Writes results/cortex_exploratory/raw_<control>_a<alpha>.csv (+ per-gene file for lowfrac, 1.0).
Scores per donor and design (a additive, b +squares, c +squares+pairs, c_shuf = c with the pairwise-product columns row-shuffled, i.e. carrying no interaction signal):
  within donor, 5 block folds, seed 0, three scorings: fold_own (i: fold r / ceiling of that fold's own held cells, 30-cell floor, 20 halves = old design), fold_pooled (ii: fold r on pooled labels / pooled ceiling),
  pooled (iii: stitched out-of-fold r / pooled ceiling, 200-cell floor, 50 halves), pooled_once (iii restricted to cells held out in exactly one fold: no averaging of overlapping predictions); LODO: held-out donor, 200-cell floor, 50 halves.
Shuffle control: within donor, the product columns are permuted among training cells and, separately, among held-out cells in each fold; LODO: permuted among the cells of each donor (training donors and the test donor)."""
import os, sys, time, warnings, numpy as np, pandas as pd
from pathlib import Path
warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(HERE))
from sherlock_spatial.models import flat_r, cen, design, pool_setup, pool_score, fold_score
CTRL, ALPHA = sys.argv[1], float(sys.argv[2]); NULL = len(sys.argv) > 3 and sys.argv[3] == "null"; PRIMARY = CTRL == "lowfrac" and ALPHA == 1.0 and not NULL
src = (HERE / "scripts/08_seaad.py").read_text(); head = src.split("def genesets(")[0].replace("args = ap.parse_args()", "args = ap.parse_args([])")
G = {"__file__": str(HERE / "scripts/08_seaad.py"), "__name__": "seaad_head"}; exec(compile(head, "08_seaad_head", "exec"), G); G["USE"] = set(G["donor"])
build, labels, genes, log = G["build"], G["labels"], G["genes"], G["log"]
ref = pd.read_csv(HERE / "results/gene_sets_reference.csv"); ref = ref[ref.tissue == "cortex"].set_index("gene"); assert set(genes) == set(ref.index)
GS = {"all140": np.ones(len(genes), bool)}
for rule, col in (("A", "rule_a_threshold_set"), ("B", "rule_b_rank_set")):
    for kind in ("focal", "other"): GS[f"{rule}_{kind}"] = np.array([ref.loc[g, col] == kind for g in genes])
DES = ["a_additive", "b_squares", "c_squares_pairs", "c_shuf"]
d = build("neurons"); pair, sup, pert = labels(d); Y = d["X"]; dons = sorted(set(d["donor"]))
lab = pert[CTRL]; use = lab != "drop"; names = sorted(set(lab[use]) - {"NTC"}); nl = len(names); idx = {n: i for i, n in enumerate(names)}; li = np.array([idx[x] if x in idx else (nl if x == "NTC" else -1) for x in lab])
Ds = {dn: design(d["Fn"], dn) for dn in DES[:3]}; NB = Ds["b_squares"].shape[1] + 1   # columns of aug(b); product columns follow
def aug(X): return np.c_[np.ones(len(X)), X]
def solve(XtX, XtY): P = np.eye(XtX.shape[0]) * ALPHA; P[0, 0] = 0; return np.linalg.solve(XtX + P, XtY)
def r2g(Yh, Pm): sst = ((Yh - Yh.mean(0)) ** 2).sum(0); return 1 - ((Yh - Pm) ** 2).sum(0) / np.maximum(sst, 1e-12)
if NULL:   # negative control for the pooled design: expression rows permuted among the cells of each donor (labels and features kept): no model can have a real effect signal, so r > 0 means leakage
    for k, p in enumerate(dons): ii = np.where(d["donor"] == p)[0]; Y[ii] = Y[ii][np.random.default_rng(9000 + k).permutation(len(ii))]
rows, gr = [], []
def emit(scope, variant, p, fold, S, res):
    for dn, o in res.items():
        for g in GS: rc = o[g][0]; cc = S["cl"][g][0]; rows.append(dict(control=CTRL, alpha=ALPHA, gene_set=g, scope=scope, variant=variant, donor=p, fold=fold, design=dn, n_labels=S["nk"], r_contrast=rc, ceiling=cc, frac=rc / cc))
suff = {dn: {} for dn in DES}; XA = {}
for k, p in enumerate(dons):
    ii = np.where((d["donor"] == p) & use)[0]; Xs = {dn: aug(Ds[dn][ii]) for dn in DES[:3]}; Xc = Xs["c_squares_pairs"].copy(); sh = np.random.default_rng(7000 + k).permutation(len(ii)); Xc[:, NB:] = Xc[sh][:, NB:]; Xs["c_shuf"] = Xc; XA[p] = (ii, Xs)
    for dn in DES: suff[dn][p] = (Xs[dn].T @ Xs[dn], Xs[dn].T @ Y[ii].astype(np.float64))
tot = {dn: (sum(v[0] for v in suff[dn].values()), sum(v[1] for v in suff[dn].values())) for dn in DES}
for k, p in enumerate(dons):
    ii, Xs = XA[p]; Ys = Y[ii].astype(np.float64); lw = li[ii]; holds = [d["hold"][ii, r] for r in range(5)]; cnt = np.sum(holds, 0).astype(float); rs = np.random.default_rng(100 + k)
    Sp = pool_setup(Ys, lw, nl, cnt, GS, np.random.default_rng(1000 + k))
    if Sp is not None:
        Sf = [pool_setup(Ys, lw, nl, h.astype(float), GS, np.random.default_rng(2000 + 10 * k + r), min_cells=30, n_half=20) for r, h in enumerate(holds)]
        Ps = {dn: np.zeros(Ys.shape) for dn in DES}; dR = {"b_squares": [], "c_squares_pairs": []}
        for rep, h in enumerate(holds):
            if h.sum() == 0: continue
            tr = ~h; Pf = {}
            for dn in DES:
                X = Xs[dn]
                if dn == "c_shuf":
                    X = X.copy()
                    for m in (tr, h): ids = np.where(m)[0]; X[ids, NB:] = Xs["c_squares_pairs"][rs.permutation(ids)][:, NB:]
                B = solve(X[tr].T @ X[tr], X[tr].T @ Ys[tr]); Pf[dn] = X[h] @ B; Ps[dn][h] += Pf[dn]
                if PRIMARY and dn in dR: dR[dn].append(r2g(Ys[h], Pf[dn]))
            fs = fold_score(Sp, Ys[h], lw[h], Pf, GS)
            if fs: emit("within", "fold_pooled", p, rep, Sp, fs[1])
            if Sf[rep] is not None:
                Pt = {dn: np.zeros(Ys.shape) for dn in DES}
                for dn in DES: Pt[dn][h] = Pf[dn]
                emit("within", "fold_own", p, rep, Sf[rep], pool_score(Sf[rep], Ys, Pt, h.astype(float), GS))
        emit("within", "pooled", p, -1, Sp, pool_score(Sp, Ys, Ps, cnt, GS))
        c1 = (cnt == 1).astype(float); S1 = pool_setup(Ys, lw, nl, c1, GS, np.random.default_rng(3000 + k))   # cells held out in exactly one fold: no averaging of overlapping predictions
        if S1 is not None: emit("within", "pooled_once", p, -1, S1, pool_score(S1, Ys, Ps, c1, GS))
        if PRIMARY: gr.append(dict(setting="within", delta=(np.stack(dR["c_squares_pairs"]) - np.stack(dR["b_squares"])).mean(0), fold_deltas=np.stack(dR["c_squares_pairs"]) - np.stack(dR["b_squares"])))
    Sl = pool_setup(Ys, lw, nl, np.ones(len(ii)), GS, np.random.default_rng(5000 + k)); Pl = {}
    for dn in DES: B = solve(tot[dn][0] - suff[dn][p][0], tot[dn][1] - suff[dn][p][1]); Pl[dn] = Xs[dn] @ B
    if Sl is not None: emit("lodo", "lodo", p, 0, Sl, pool_score(Sl, Ys, Pl, np.ones(len(ii)), GS))
    if PRIMARY: gr.append(dict(setting="lodo", delta=r2g(Ys, Pl["c_squares_pairs"]) - r2g(Ys, Pl["b_squares"]), fold_deltas=None))
    if k % 5 == 4: log(f"{CTRL} a{ALPHA}: donor {k + 1}/{len(dons)}")
out = HERE / "results/cortex_exploratory"; out.mkdir(exist_ok=True); pd.DataFrame(rows).to_csv(out / (f"null_{CTRL}_a{ALPHA}.csv" if NULL else f"raw_{CTRL}_a{ALPHA}.csv"), index=False)
if PRIMARY:
    E = []
    for st in ("within", "lodo"):
        D_ = np.stack([r["delta"] for r in gr if r["setting"] == st]); E.append(pd.DataFrame({"gene": genes, f"delta_r2_{st}_mean": D_.mean(0), f"delta_r2_{st}_sd_over_donors": D_.std(0, ddof=1), f"donors_positive_{st}": (D_ > 0).sum(0), f"n_donors_{st}": len(D_)}).set_index("gene"))
    IG = pd.concat(E, axis=1).reset_index(); IG["rule_a"] = IG.gene.map(ref.rule_a_threshold_set); IG["rule_b"] = IG.gene.map(ref.rule_b_rank_set); IG.to_csv(out / "interaction_genes_exploratory.csv", index=False)
log("DONE")

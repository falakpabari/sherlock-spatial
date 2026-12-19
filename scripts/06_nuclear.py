"""Nucleus-only refit on SNU21: nuclear vs depth-matched whole-cell vs full whole-cell counts, same setup as scripts/05_f_items.py (ridge alpha 1.0, lowfrac controls,
block holdout 5x5 tiles 20 percent, repeats 0..4 x seeds 0,1,2, contrast score = contrast r / ceiling sqrt(2 rho / (1 + rho)) (sherlock_spatial.models.ceiling_bound) of the same metric, on pooled out-of-fold cells (5 block folds stitched per seed; labels with >= 200 cells; 50 halves; spread = sd of per-fold r / pooled ceiling over the 5 folds), models a additive,
b +squares, c +squares+pairs; gene sets 63 / 285; fold value = mean over seeds, spread = sd over the 5 folds).
Whole-cell counts are thinned per cell by a multivariate hypergeometric draw (rng seed 0) to that cell's nuclear transcript total; log2 CPM is computed AFTER thinning/selection,
over the 347 genes shared with the nuclear counts of the companion project.
Usage: python scripts/06_nuclear.py --counts snu21_myeloid_counts.npz --meta xenium_meta.csv --genes genes.txt [--seeds 0,1,2]"""
import sys, argparse, time, warnings
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad
from sklearn.linear_model import Ridge
warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(HERE))
from spatialkit.holdout import holdout_block
from sherlock_spatial.data import INPUT, MYELOID_63, SPILLOVER_285, lcpm
from sherlock_spatial.models import within_patient, design, effects, flat_r, cen, ceilings
ap = argparse.ArgumentParser(); ap.add_argument("--counts", required=True); ap.add_argument("--meta", required=True); ap.add_argument("--genes", required=True); ap.add_argument("--seeds", default="0,1,2"); ap.add_argument("--pooled", action="store_true", help="pooled out-of-fold scoring (on probation, not used by the paper); writes to results/pooled_probation"); args = ap.parse_args()
SEEDS = [int(s) for s in args.seeds.split(",")]; NREP = 5; MIN_HELD = 30; NT = ("myeloid", "microglia"); DESIGNS = ["a_additive", "b_squares", "c_squares_pairs"]; ALPHA = 1.0; CTRL = "lowfrac"; P = "SNU21"
POOLED = args.pooled; OUT = HERE / ("results/pooled_probation" if POOLED else "results"); OUT.mkdir(parents=True, exist_ok=True); MIN_HELD = 30   # default: per fold, own ceiling (30-cell floor, 20 halves), matched bound
T0 = time.time()
A_all = ad.read_h5ad(INPUT); A_all = A_all[(A_all.obs.patient.astype(str) == P).values].copy()   # SNU21 only; holdouts are drawn per patient section so this is equivalent
genes = np.array(A_all.var_names); types = list(A_all.uns["neighbor_types"]); nm = [i for i, t in enumerate(types) if t not in NT]
g63 = pd.read_csv(MYELOID_63)["gene"].tolist(); g285 = pd.read_csv(SPILLOVER_285)["gene"].tolist()
keepmask = (A_all.obs[f"pert_{CTRL}"] != "drop").values; A = A_all[keepmask]; lab = A.obs[f"pert_{CTRL}"].astype(str).values
F = A.obsm["neighbor_fractions"][:, nm]; sec = A_all.obs["section"].astype(str).values; xy = A_all.obsm["spatial"]
def folds():  # (rep, seed, train, held) over kept cells, exactly as scripts/05_f_items.py (single patient)
    for seed in SEEDS:
        for rep in range(NREP):
            held_all = holdout_block(xy, rep, grid=5, fraction=0.2, seed=seed)  # one section (SNU21)
            assert len(set(sec)) == 1
            held = held_all[keepmask]; yield rep, seed, ~held, held

m = pd.read_csv(args.meta); cg = open(args.genes).read().split(); z = np.load(args.counts); ALL, NUC = z["all"].astype(np.float64), z["nuc"].astype(np.float64)
cid = pd.Index(m.cell_id.astype(str)); r = cid.get_indexer(A_all.obs["cell_id"].astype(str).values); gi = pd.Index(cg).get_indexer(genes)
print(f"cells: Sherlock SNU21 {A_all.n_obs}, in 4480 meta {int((r >= 0).sum())}, 4480 meta {len(m)}; genes: Sherlock {len(genes)}, matched {int((gi >= 0).sum())}, missing {list(genes[gi < 0])}", flush=True)
assert (r >= 0).all(); gsel = np.where(gi >= 0)[0]; cols = gi[gsel]; gn = genes[gsel]
ALL = ALL[r][:, cols]; NUC = NUC[r][:, cols]; Xs = A_all.X; Xs = Xs.toarray() if hasattr(Xs, "toarray") else np.asarray(Xs)
print("whole-cell counts equal Sherlock input on matched genes:", float((Xs[:, gsel] == ALL).mean()), flush=True)
n_nuc = NUC.sum(1); rng = np.random.default_rng(0); THIN = np.stack([rng.multivariate_hypergeometric(a.astype(np.int64), int(k)) for a, k in zip(ALL, n_nuc)]).astype(np.float64); assert np.allclose(THIN.sum(1), n_nuc)
print(f"median counts/cell whole {np.median(ALL.sum(1)):.0f} nuclear {np.median(n_nuc):.0f}; cells with 0 nuclear counts {int((n_nuc == 0).sum())}", flush=True)
MATS = {"nuclear": NUC, "wholecell_depthmatched": THIN, "wholecell_full": ALL}; GS = {"my63": np.isin(gn, g63), "non285": np.isin(gn, g285)}; print("gene set sizes in the matched 347:", {k: int(v.sum()) for k, v in GS.items()}, flush=True)
rows = []
if not POOLED:
    for mn, M in MATS.items():
        Yall = lcpm(M)[keepmask]
        for rep, seed, train, held in folds():
            labh = lab[held]; nh = pd.Series(labh).value_counts(); keep = [l for l in nh.index if l != "NTC" and nh[l] >= MIN_HELD]
            Yh = Yall[held]; Eo = effects(Yh, labh, keep); cl = ceilings(Yh, labh, keep, np.random.default_rng(rep + 1000 * seed), GS, n=20)
            for dn in DESIGNS:
                X = design(F, dn); Pm = Ridge(alpha=ALPHA).fit(X[train], Yall[train]).predict(X[held]); Ep = effects(Pm, labh, keep)
                for g, mk in GS.items():
                    rc = flat_r(cen(Ep[:, mk]), cen(Eo[:, mk])); rp = flat_r(Ep[:, mk], Eo[:, mk]); cc, cp = cl[g]
                    rows.append(dict(matrix=mn, gene_set=g, design=dn, fold=rep, seed=seed, setting="within", r_contrast=rc, ceiling_contrast=cc, frac_contrast=rc / cc, r_pooled=rp, ceiling_pooled=cp, frac_pooled=rp / cp))
        print(f"[{time.time() - T0:.0f}s] {mn} done", flush=True)
else:
    names = sorted(set(lab) - {"NTC"}); nl = len(names); mp = {n: i for i, n in enumerate(names)}; mp["NTC"] = nl; lint = np.array([mp[x] for x in lab])
    holds_by_seed = {seed: [h for rep_, sd_, tr_, h in folds() if sd_ == seed] for seed in SEEDS}
    for mn, M in MATS.items():
        Yall = lcpm(M)[keepmask]
        for seed in SEEDS: within_patient(Yall, F, lint, nl, holds_by_seed[seed], DESIGNS, [ALPHA], GS, 1000 * seed + 17, dict(matrix=mn, seed=seed), rows)
        print(f"[{time.time() - T0:.0f}s] {mn} done", flush=True)
R = pd.DataFrame(rows); (HERE / "work").mkdir(exist_ok=True); R.to_csv(HERE / "work/f_nuclear_raw.csv", index=False)
Rw = R[R.setting == "within"]; Rp = R[R.setting == "within_pooled"]
W = Rw.groupby(["matrix", "gene_set", "design", "fold"])[["frac_contrast", "frac_pooled", "r_contrast", "ceiling_contrast"]].mean().reset_index(); Pp = (Rp if POOLED else Rw).groupby(["matrix", "gene_set", "design"])[["frac_contrast", "frac_pooled", "r_contrast", "ceiling_contrast"]].mean()
out = []
for (mn, g), d in W.groupby(["matrix", "gene_set"]):
    P_ = {dn: d[d.design == dn].sort_values("fold") for dn in DESIGNS}; pp = {dn: Pp.loc[(mn, g, dn)] for dn in DESIGNS}
    for dn, lo in [("a_additive", None), ("b_squares", "a_additive"), ("c_squares_pairs", "b_squares")]:
        v = P_[dn].frac_contrast.values; gv = v - P_[lo].frac_contrast.values if lo else np.full(len(v), np.nan)
        out.append(dict(gene_set=g, matrix=mn, model=dn, fraction_of_ceiling_mean=pp[dn].frac_contrast, fraction_of_ceiling_sd=v.std(ddof=1), fraction_fold_mean=v.mean(), pairwise_gain_pooled=(pp[dn].frac_contrast - pp[lo].frac_contrast) if lo else np.nan, pairwise_gain_definition=("none" if not lo else f"{dn} minus {lo}"),
                        pairwise_gain_mean=np.nanmean(gv) if lo else np.nan, pairwise_gain_sd=gv.std(ddof=1) if lo else np.nan, n_folds_positive=int((gv > 0).sum()) if lo else np.nan, n_folds=len(v),
                        r_contrast_mean=pp[dn].r_contrast, ceiling_contrast_mean=pp[dn].ceiling_contrast, fraction_pooled_mean=pp[dn].frac_pooled))
pd.DataFrame(out).sort_values(["gene_set", "matrix", "model"]).to_csv(OUT / "f_nuclear.csv", index=False); print(pd.DataFrame(out).round(4).to_string(), flush=True)

print("DONE", time.time() - T0)

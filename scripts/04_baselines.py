"""All five spatial-block folds on SNU21 for the cell-type-only, linear-on-fractions and subtype+fractions baselines (mean +- sd) and the
shuffled-neighborhood placebo (training cells' neighbor fractions permuted among training cells).
Metric: Pearson r between predicted and observed held-out average neighborhood-vs-control effect (mean log2(CP10K+1) difference), reported also as a fraction of the split-half
(Spearman-Brown) noise ceiling of that held-out effect matrix. Same folds/helper as the 4480 pipeline (holdout_block_rep0-4 stored in the input).
Usage: python scripts/04_baselines.py"""
import sys
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad
from scipy.stats import pearsonr
from sklearn.linear_model import Ridge
HERE = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(HERE))
from sherlock_spatial.data import INPUT, lcpm
OUT = HERE / "results"; OUT.mkdir(parents=True, exist_ok=True)
MIN_HELD = 30; NT = ("myeloid", "microglia")

A0 = ad.read_h5ad(INPUT); A0 = A0[A0.obs["section"] == "SNU21"].copy()
types = list(A0.uns["neighbor_types"]); nm_cols = [i for i, t in enumerate(types) if t not in NT]
def r2_pooled(Y, Yh): return float(1 - ((Y - Yh) ** 2).sum() / ((Y - Y.mean(0)) ** 2).sum())
def effects(Ym, lm, labels, ctrl="NTC"):
    c = Ym[lm == ctrl].mean(0); return pd.DataFrame({l: Ym[lm == l].mean(0) - c for l in labels}).T
def flat_r(a, b): idx = [l for l in a.index if l in b.index]; return float(pearsonr(a.loc[idx].values.ravel(), b.loc[idx].values.ravel())[0])
def ceiling(Yh, labh, labels, rng, n=20):
    rs = []
    for _ in range(n):
        half = rng.random(len(labh)) < 0.5; rs.append(flat_r(effects(Yh[half], labh[half], labels), effects(Yh[~half], labh[~half], labels)))
    r = float(np.mean(rs)); return r, 2 * r / (1 + r)

rows = []
for CTRL in ("lowfrac", "avgcomp"):
    A = A0[A0.obs[f"pert_{CTRL}"] != "drop"].copy(); lab = A.obs[f"pert_{CTRL}"].astype(str).values
    X = A.X.toarray().astype(np.float64); Y = lcpm(X); Fn = A.obsm["neighbor_fractions"][:, nm_cols]
    sub = pd.get_dummies(A.obs["celltype"].astype(str)).values.astype(float)
    for rep in range(5):
        held = A.obs[f"holdout_block_rep{rep}"].values.astype(bool); tr = ~held; labh = lab[held]
        nh = pd.Series(labh).value_counts(); keep = [l for l in nh.index if l != "NTC" and nh[l] >= MIN_HELD]
        obs_eff = effects(Y[held], labh, keep); rng = np.random.default_rng(rep); r_half, ceil = ceiling(Y[held], labh, keep, rng)
        def predicted_effects(Yh): c = Yh[held][labh == "NTC"].mean(0); return pd.DataFrame({l: Yh[held][labh == l].mean(0) - c for l in keep}).T
        for placebo in (False, True):
            prng = np.random.default_rng(1000 + rep); perm = np.arange(len(lab))
            if placebo: tri = np.where(tr)[0]; perm[tri] = prng.permutation(tri)      # training cells' neighborhoods permuted among training cells
            Ftr = Fn[perm]                                                              # row i: the neighborhood now attached to cell i's expression (training rows only differ)
            fits = {}
            if not placebo:
                mu = np.stack([Y[tr][sub[tr, j] == 1].mean(0) for j in range(sub.shape[1])]); fits["cell-type (myeloid subtype) only"] = sub @ mu
            fits["linear on neighbor fractions"] = Ridge(alpha=1.0).fit(Ftr[tr], Y[tr]).predict(Fn)
            fits["linear on subtype + neighbor fractions"] = Ridge(alpha=1.0).fit(np.c_[sub, Ftr][tr], Y[tr]).predict(np.c_[sub, Fn])
            for name, Yh in fits.items():
                pe = predicted_effects(Yh); r = flat_r(pe, obs_eff) if pe.values.std() > 1e-12 else float("nan")
                rows.append(dict(control=CTRL, fold=rep, method=name, placebo=placebo, effect_r=r, effect_r_fraction_of_ceiling=r / ceil, r2_log2cpm_pooled=r2_pooled(Y[held], Yh[held]), ceiling_sb=ceil))
        print(CTRL, "fold", rep, "held", int(held.sum()), "labels", len(keep), "ceiling %.3f" % ceil, flush=True)
long = pd.DataFrame(rows); long.to_csv(OUT / "baselines_fold_metrics_long.csv", index=False)
g = long.groupby(["control", "method", "placebo"])
summ = g.agg(effect_r_mean=("effect_r", "mean"), effect_r_sd=("effect_r", "std"), frac_ceiling_mean=("effect_r_fraction_of_ceiling", "mean"), frac_ceiling_sd=("effect_r_fraction_of_ceiling", "std"),
             r2_log2cpm_mean=("r2_log2cpm_pooled", "mean"), r2_log2cpm_sd=("r2_log2cpm_pooled", "std"), n_folds=("fold", "nunique")).reset_index(); summ.to_csv(OUT / "baselines_fold_metrics_summary.csv", index=False)
pd.set_option("display.width", 250); print(summ.round(3).to_string(index=False), flush=True)

print("DONE", flush=True)

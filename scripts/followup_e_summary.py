"""Summarise results/cortex_exploratory/raw_*.csv: per-donor table, grid (gain mean, sd over donors, donors positive), shuffle control, and the interaction-gene enrichment test.
Usage: python3 scripts/followup_e_summary.py"""
import glob, numpy as np, pandas as pd
from pathlib import Path
from scipy.stats import hypergeom
HERE = Path(__file__).resolve().parent.parent; O = HERE / "results/cortex_exploratory"
R = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(str(O / "raw_*.csv")))], ignore_index=True)
PD = R.groupby(["control", "alpha", "gene_set", "scope", "variant", "donor", "design"]).frac.mean().unstack("design").reset_index()   # mean over folds for fold variants
for hi, lo, nm in (("c_squares_pairs", "b_squares", "gain_pairs_after_sq"), ("b_squares", "a_additive", "gain_sq_over_add"), ("c_shuf", "b_squares", "gain_shuffled_pairs_after_sq")): PD[nm] = PD[hi] - PD[lo]
PD.to_csv(O / "per_donor.csv", index=False)
rows = []
for k, x in PD.groupby(["control", "alpha", "gene_set", "scope", "variant"]):
    r = dict(zip(["control", "alpha", "gene_set", "scope", "variant"], k)); r["n_donors"] = len(x)
    for c in ("a_additive", "b_squares", "c_squares_pairs", "c_shuf"): r["frac_" + c] = x[c].mean()
    r["n_donors_frac_c_above_1"] = int((x.c_squares_pairs > 1).sum())
    for nm in ("gain_pairs_after_sq", "gain_sq_over_add", "gain_shuffled_pairs_after_sq"): r[nm + "_mean"] = x[nm].mean(); r[nm + "_sd"] = x[nm].std(ddof=1); r[nm + "_donors_pos"] = int((x[nm] > 0).sum())
    rows.append(r)
G = pd.DataFrame(rows); G.to_csv(O / "grid.csv", index=False)
# enrichment
IG = pd.read_csv(O / "interaction_genes_exploratory.csv"); out = []
for st in ("within", "lodo"):
    top = IG.sort_values(f"delta_r2_{st}_mean", ascending=False).head(15)
    for rule, col in (("A", "rule_a"), ("B", "rule_b")):
        for kind in ("focal", "other"):
            K = int((IG[col] == kind).sum()); kk = int((top[col] == kind).sum()); out.append(dict(setting=st, rule=rule, set=kind, set_size=K, n_genes=len(IG), top_n=15, in_top=kk, expected=15 * K / len(IG), p_enrichment=hypergeom.sf(kk - 1, len(IG), K, 15), p_depletion=hypergeom.cdf(kk, len(IG), K, 15)))
    print(st, "top15:", ", ".join(f"{g} ({a}/{b})" for g, a, b in zip(top.gene, top.rule_a, top.rule_b)), "| delta R2 top", top[f"delta_r2_{st}_mean"].round(5).tolist()[:3], "median all", IG[f"delta_r2_{st}_mean"].median(), "max", IG[f"delta_r2_{st}_mean"].max(), "n>0", int((IG[f"delta_r2_{st}_mean"] > 0).sum()))
pd.DataFrame(out).to_csv(O / "enrichment.csv", index=False); IG.sort_values("delta_r2_within_mean", ascending=False).to_csv(O / "interaction_genes_exploratory.csv", index=False)
pd.set_option("display.width", 250); print(pd.DataFrame(out).round(4).to_string())
p = G[(G.control == "lowfrac") & (G.alpha == 1.0) & (G.gene_set == "all140")]; print(p[["scope", "variant", "frac_a_additive", "frac_b_squares", "frac_c_squares_pairs", "frac_c_shuf", "gain_pairs_after_sq_mean", "gain_pairs_after_sq_sd", "gain_pairs_after_sq_donors_pos", "gain_shuffled_pairs_after_sq_mean", "gain_shuffled_pairs_after_sq_donors_pos", "n_donors"]].round(4).to_string())
# leakage control: expression permuted within donor (null_*.csv): raw contrast r by design (the ceiling is meaningless here); r > 0 for pooled scoring but not for fold scoring means the pooled design leaks
N = pd.read_csv(O / "null_lowfrac_a1.0.csv"); N = N[N.gene_set == "all140"].groupby(["scope", "variant", "donor", "design"]).r_contrast.mean().unstack("design").reset_index()
for hi, lo, nm in (("c_squares_pairs", "b_squares", "r_gain_pairs_after_sq"), ("b_squares", "a_additive", "r_gain_sq_over_add")): N[nm] = N[hi] - N[lo]
rows = []
for k, x in N.groupby(["scope", "variant"]):
    r = dict(scope=k[0], variant=k[1], n_donors=len(x))
    for c in ("a_additive", "b_squares", "c_squares_pairs", "c_shuf"): r["r_" + c] = x[c].mean()
    for nm in ("r_gain_pairs_after_sq", "r_gain_sq_over_add"): r[nm + "_mean"] = x[nm].mean(); r[nm + "_sd"] = x[nm].std(ddof=1); r[nm + "_donors_pos"] = int((x[nm] > 0).sum())
    rows.append(r)
NC = pd.DataFrame(rows); NC.to_csv(O / "null_check.csv", index=False); print(NC.round(4).to_string())

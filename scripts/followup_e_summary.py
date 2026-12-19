"""Summarise results/cortex_exploratory/raw_*.csv: per-donor table, grid (gain mean, sd over donors, donors positive), shuffle control, and the interaction-gene enrichment test.
Usage: python3 scripts/followup_e_summary.py"""
import glob, numpy as np, pandas as pd
from pathlib import Path
from scipy.stats import hypergeom
HERE = Path(__file__).resolve().parent.parent; O = HERE / "results/cortex_exploratory"
R = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(str(O / "raw_*.csv")))], ignore_index=True); R = R[R.variant.isin(["fold_own", "fold_pooled", "lodo"])]   # stitched (pooled out-of-fold) variants are probation only
N = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(str(O / "null_*.csv")))], ignore_index=True); N = N[N.variant.isin(["fold_own", "fold_pooled", "lodo"])]
K = ["control", "alpha", "gene_set", "variant", "donor", "fold"]
ce = R[R.design == "a_additive"][K + ["ceiling"]].rename(columns={"ceiling": "ceil_real"}); N = N.merge(ce, on=K, how="left"); N["frac"] = N.r_contrast / N.ceil_real   # null fractions use the real-data ceiling
def per_donor(D, tag=""):
    x = D.groupby(["control", "alpha", "gene_set", "scope", "variant", "donor", "design"])[["frac", "r_contrast"]].mean().reset_index(); f = x.pivot_table(index=["control", "alpha", "gene_set", "scope", "variant", "donor"], columns="design", values="frac")
    r = x.pivot_table(index=["control", "alpha", "gene_set", "scope", "variant", "donor"], columns="design", values="r_contrast").add_suffix("_r"); return f.join(r).reset_index()
PD = per_donor(R); PN = per_donor(N)
for hi, lo, nm in (("c_squares_pairs", "b_squares", "gain_pairs_after_sq"), ("b_squares", "a_additive", "gain_sq_over_add"), ("c_shuf", "b_squares", "gain_shuffled_pairs_after_sq")): PD[nm] = PD[hi] - PD[lo]
PN["null_gain"] = PN.c_squares_pairs - PN.b_squares
PD = PD.merge(PN[["control", "alpha", "gene_set", "variant", "donor", "null_gain", "a_additive_r", "b_squares_r", "c_squares_pairs_r"]].rename(columns={"a_additive_r": "null_r_a", "b_squares_r": "null_r_b", "c_squares_pairs_r": "null_r_c"}), on=["control", "alpha", "gene_set", "variant", "donor"], how="left")
PD = PD.drop(columns=[c for c in PD.columns if c.endswith("_r") and not c.startswith("null")]); PD.to_csv(O / "per_donor.csv", index=False)
rows = []
for k, x in PD.groupby(["control", "alpha", "gene_set", "scope", "variant"]):
    r = dict(zip(["control", "alpha", "gene_set", "scope", "variant"], k)); r["n_donors"] = len(x)
    for c in ("a_additive", "b_squares", "c_squares_pairs", "c_shuf"): r["frac_" + c] = x[c].mean()
    r["n_donors_frac_c_above_1"] = int((x.c_squares_pairs > 1).sum()); r["max_donor_frac_any_model"] = x[["a_additive", "b_squares", "c_squares_pairs"]].max().max()
    for nm in ("gain_pairs_after_sq", "gain_sq_over_add", "gain_shuffled_pairs_after_sq"): r[nm + "_mean"] = x[nm].mean(); r[nm + "_sd"] = x[nm].std(ddof=1); r[nm + "_donors_pos"] = int((x[nm] > 0).sum())
    d = x.gain_pairs_after_sq - x.gain_shuffled_pairs_after_sq; r["net_gain_mean"] = d.mean(); r["net_gain_sd"] = d.std(ddof=1); r["net_gain_donors_pos"] = int((d > 0).sum())
    r["null_gain_mean"] = x.null_gain.mean(); r["null_gain_donors_pos"] = int((x.null_gain > 0).sum()); r["null_r_max_abs"] = max(abs(x.null_r_a.mean()), abs(x.null_r_b.mean()), abs(x.null_r_c.mean()))
    r["null_rule_pass"] = bool(r["null_gain_mean"] <= 0.005 and r["null_r_max_abs"] < 0.02); rows.append(r)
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
print(G[(G.control == "lowfrac") & (G.alpha == 1.0) & (G.gene_set == "all140")][["scope", "variant", "frac_a_additive", "frac_b_squares", "frac_c_squares_pairs", "gain_pairs_after_sq_mean", "gain_pairs_after_sq_donors_pos", "gain_shuffled_pairs_after_sq_mean", "null_gain_mean", "null_r_max_abs", "null_rule_pass"]].round(4).to_string())

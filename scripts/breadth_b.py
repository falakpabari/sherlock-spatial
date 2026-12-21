"""Breadth suite, direction B (cell from niche; 4762 suite), scored under the preregistered rule of docs/PREREGISTRATION_BREADTH.md from the STORED per-fold tables (no refit):
  SEA-AD neurons: results/cortex_exploratory/{raw,null}_lowfrac_a1.0.csv (scripts/followup_e_cortex_exploratory.py), variant fold_pooled (per-fold r on the pooled labels / pooled ceiling = the adopted within-sample score) and lodo.
  Zenodo 16703438: results/confirmatory/zenodo16703438_{raw,null}_lowfrac_a1.0.csv (scripts/confirmatory_zenodo16703438.py), scope within (same scoring) and lodo.
Primary = all panel genes, lowfrac, ridge alpha 1.0, designs a additive / b +squares / c +squares+pairs / c_shuf (pair columns row-shuffled among each unit's cells).
Permuted-expression null: expression rows permuted among each unit's cells; its r is divided by the REAL-data ceiling of the same unit, fold and design (a ceiling on permuted data is about 0; same convention as the confirmatory summary step).
Writes results/breadth/<dataset>/B_per_unit.csv (one row per unit and scope) and B_summary.csv (one row per scope, with the claim 3 / 4 verdicts).
  SIMVI melanoma: results/breadth/simvi_melanoma[/tcd8]/raw/B_{raw,null}.csv (scripts/breadth_b_melanoma.py). If no unit has a valid score the two claims are written as cannot be decided.
  CosMx NSCLC: results/breadth/cosmx_nsclc/raw/B_{raw,null}.csv (scripts/breadth_b_nsclc.py).
  GBM: results/breadth/gbm/raw/B_{raw,null}.csv (scripts/breadth_b_gbm.py); optional 2nd argument authors_focal, authors_other, A_focal, ... (subsets, never a claim).
Usage: python3 scripts/breadth_b.py {seaad,zenodo,simvi_melanoma,simvi_melanoma/tcd8,cosmx_nsclc,gbm} [gene set, NSCLC and GBM only]"""
import sys, json, numpy as np, pandas as pd
from pathlib import Path
HERE = Path(__file__).resolve().parent.parent; DS = sys.argv[1]; OUT = HERE / "results/breadth" / DS; OUT.mkdir(parents=True, exist_ok=True)
if DS == "seaad":
    R = pd.read_csv(HERE / "results/cortex_exploratory/raw_lowfrac_a1.0.csv"); N = pd.read_csv(HERE / "results/cortex_exploratory/null_lowfrac_a1.0.csv"); GSN = "all140"
    R = R[((R.scope == "within") & (R.variant == "fold_pooled")) | (R.scope == "lodo")]; N = N[((N.scope == "within") & (N.variant == "fold_pooled")) | (N.scope == "lodo")]
    SRC = "results/cortex_exploratory/{raw,null}_lowfrac_a1.0.csv (variant fold_pooled for within)"
elif DS.startswith(("simvi_melanoma", "cosmx_nsclc", "gbm")):
    R = pd.read_csv(OUT / "raw/B_raw.csv"); N = pd.read_csv(OUT / "raw/B_null.csv"); GSN = sys.argv[2] if len(sys.argv) > 2 else ("all347" if DS == "gbm" else "all960"); SRC = "results/breadth/" + DS + "/raw/B_{raw,null}.csv"
    if len(R) == 0:
        S = pd.DataFrame([dict(dataset=DS, scope=sc, n_units=0, verdict="cannot be decided (fewer than 5 units)", source=SRC) for sc in ("within", "LOSO")]); S.to_csv(OUT / "B_summary.csv", index=False); print(S.to_string()); sys.exit(0)
else:
    R = pd.read_csv(HERE / "results/confirmatory/zenodo16703438_raw_lowfrac_a1.0.csv"); N = pd.read_csv(HERE / "results/confirmatory/zenodo16703438_null_lowfrac_a1.0.csv"); GSN = "all366"; SRC = "results/confirmatory/zenodo16703438_{raw,null}_lowfrac_a1.0.csv"
SUF = "" if len(sys.argv) <= 2 else "_" + GSN   # optional 2nd argument: a gene-set subset (reported, never a claim)
K = ["gene_set", "scope", "donor", "fold", "design"]; R = R[R.gene_set == GSN].copy(); N = N[N.gene_set == GSN].copy(); R["donor"] = R.donor.astype(str); N["donor"] = N.donor.astype(str)
real_c = R.set_index(K).ceiling; N["ceiling"] = real_c.reindex(pd.MultiIndex.from_frame(N[K])).values; assert N.ceiling.notna().all(); N["frac"] = N.r_contrast / N.ceiling
def per_unit(D):   # mean over folds (within) per unit and design
    W = D.groupby(["scope", "donor", "design"]).agg(frac=("frac", "mean"), r=("r_contrast", "mean"), ceiling=("ceiling", "mean"), n_folds=("fold", "size"), n_labels=("n_labels", "mean")).reset_index()
    fr = W.pivot_table(index=["scope", "donor"], columns="design", values="frac"); rr = W.pivot_table(index=["scope", "donor"], columns="design", values="r"); o = fr.add_prefix("frac_").join(rr.add_prefix("r_")).reset_index()
    ex = W[W.design == "b_squares"].set_index(["scope", "donor"])[["ceiling", "n_folds", "n_labels"]]; o = o.join(ex, on=["scope", "donor"]); return o
U = per_unit(R); V = per_unit(N)
for D in (U, V): D["gain"] = D.frac_c_squares_pairs - D.frac_b_squares
U["shuffled_gain"] = U.frac_c_shuf - U.frac_b_squares; U["net"] = U.gain - U.shuffled_gain
U = U.merge(V[["scope", "donor", "gain", "r_a_additive", "r_b_squares", "r_c_squares_pairs"]].rename(columns={"gain": "null_gain_permuted", "r_a_additive": "null_r_a", "r_b_squares": "null_r_b", "r_c_squares_pairs": "null_r_c"}), on=["scope", "donor"])
U["gain_minus_shuffled"] = U.gain - U.shuffled_gain; U["gain_minus_permuted"] = U.gain - U.null_gain_permuted; U.to_csv(OUT / f"B_per_unit{SUF}.csv", index=False)
rows = []
for sc, x in U.groupby("scope"):
    n = len(x); g = x.gain.mean(); pass_shuf = x.gain_minus_shuffled.mean() > 0.005; pass_perm = x.gain_minus_permuted.mean() > 0.005
    nr_max = max(abs(x.null_r_a.mean()), abs(x.null_r_b.mean()), abs(x.null_r_c.mean())); nr_lit = max(x.null_r_a.abs().mean(), x.null_r_b.abs().mean(), x.null_r_c.abs().mean())
    adopted = bool(x.null_gain_permuted.mean() <= 0.005 and nr_max < 0.02); adopted_lit = bool(x.null_gain_permuted.mean() <= 0.005 and nr_lit < 0.02)
    fails = (not pass_shuf) or (not pass_perm); small = g < 0.03
    if n < 5: verdict = "cannot be decided (fewer than 5 units)"
    elif sc == "within" and not adopted: verdict = "cannot be decided (within-sample null not adopted)"
    else: verdict = "holds" if (small or fails) else "does not hold"
    rows.append(dict(dataset=DS, scope="within" if sc == "within" else "LOSO", n_units=n, frac_a=x.frac_a_additive.mean(), frac_b=x.frac_b_squares.mean(), frac_c=x.frac_c_squares_pairs.mean(), frac_c_shuf=x.frac_c_shuf.mean(), additive_fraction_of_c=x.frac_a_additive.mean() / x.frac_c_squares_pairs.mean(),
        gain_after_squares=g, gain_sd=x.gain.std(ddof=1), units_gain_positive=int((x.gain > 0).sum()), shuffled_gain=x.shuffled_gain.mean(), net=x.net.mean(), units_net_positive=int((x.net > 0).sum()), permuted_null_gain=x.null_gain_permuted.mean(), gain_minus_permuted=x.gain_minus_permuted.mean(),
        pass_shuffled_null=bool(pass_shuf), pass_permuted_null=bool(pass_perm), gain_below_0p03=bool(small), fails_either_null=bool(fails), null_mean_abs_of_mean_r_max=nr_max, null_mean_of_abs_r_max=nr_lit, null_adopted=adopted, null_adopted_literal_mean_abs_r=adopted_lit, verdict=verdict, source=SRC))
S = pd.DataFrame(rows); S.to_csv(OUT / f"B_summary{SUF}.csv", index=False); pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40); print(S.drop(columns=["source"]).round(4).T.to_string())

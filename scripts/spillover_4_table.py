"""Aggregate raw_*.csv from scripts/spillover_3_fsuite.py into one table (same definitions as scripts/followup_h_tables.py).
Per (matrix, control, alpha, gene_set, variant) and unit = folds of one patient (mean over seeds) or LOPO patients:
 additive/squares/pairs fraction = r / ceiling of the real data; gain = c - b; shuffled gain = c_shuf - b; net = gain - shuffled gain = c - c_shuf; null (expression permuted) fractions use the real ceiling.
Usage: python scripts/spillover_4_table.py --raw a.csv,b.csv --out table.csv [--patient SNU21]"""
import argparse, numpy as np, pandas as pd
ap = argparse.ArgumentParser(); ap.add_argument("--raw"); ap.add_argument("--out"); ap.add_argument("--patient", default=None); a = ap.parse_args()
R = pd.concat([pd.read_csv(f, keep_default_na=False, na_values=[""]) for f in a.raw.split(",")], ignore_index=True); R["frac"] = R.r_contrast / R.ceiling
out = []
for (mx, ctrl, alpha, gs, var), x in R.groupby(["matrix", "control", "alpha", "gene_set", "variant"]):
    for p in sorted(set(x.patient)) if var != "lopo" else ["all_heldout"]:
        if a.patient and p != a.patient and var != "lopo": continue
        unit_col = "fold" if var != "lopo" else "patient"
        def piv(e, v):
            y = x[(x.expr == e)] if var == "lopo" else x[(x.expr == e) & (x.patient == p)]
            return y.groupby([unit_col, "design"])[v].mean().unstack("design")
        T = piv("real", "frac"); Tn = piv("null", "frac"); Tnr = piv("null", "r_contrast")
        if "c_squares_pairs" not in T: continue
        g = T.c_squares_pairs - T.b_squares; sh = T.c_shuf - T.b_squares; net = g - sh; ng = Tn.c_squares_pairs - Tn.b_squares
        out.append(dict(matrix=mx, control=ctrl, alpha=alpha, gene_set=gs, scoring=var, patient=p, n_units=len(T), n_labels_mean=x.n_labels.mean(), additive_fraction=T.a_additive.mean(), squares_fraction=T.b_squares.mean(), pairs_fraction=T.c_squares_pairs.mean(),
                        gain_after_squares=g.mean(), gain_sd=g.std(ddof=1), gain_positive=int((g > 0).sum()), shuffled_gain=sh.mean(), shuffled_sd=sh.std(ddof=1), shuffled_positive=int((sh > 0).sum()), net=net.mean(), net_sd=net.std(ddof=1), net_positive=int((net > 0).sum()),
                        null_additive_fraction=Tn.a_additive.mean(), null_additive_r=Tnr.a_additive.mean(), null_gain=ng.mean(), null_gain_positive=int((ng > 0).sum()), placebo_fraction=T.placebo.mean(), null_placebo_fraction=Tn.placebo.mean(),
                        any_fraction_above_1=bool((T[["a_additive", "b_squares", "c_squares_pairs"]] > 1).any().any()), max_fraction=float(T[["a_additive", "b_squares", "c_squares_pairs"]].max().max())))
D = pd.DataFrame(out); D.to_csv(a.out, index=False); pd.set_option("display.width", 250); print(D.round(4).drop(columns=["alpha"]).to_string(index=False))

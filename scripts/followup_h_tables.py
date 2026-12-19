"""Permuted-expression control table (results/permuted_control.csv) and gain-with-shuffled-columns table (results/gain_with_shuffled_control.csv) for GBM (results/gbm_controls/raw_*.csv) and cortex neurons (results/cortex_exploratory/*.csv).
Fractions: real = r / ceiling; null (expression permuted within patient/donor) = r_null / ceiling of the REAL data (the null ceiling is meaningless). Units: GBM within = patients (mean over seeds and folds), SNU21 fold rows = 5 folds (mean over seeds), LOPO = patients; cortex = donors.
Usage: python3 scripts/followup_h_tables.py"""
import glob, numpy as np, pandas as pd
from pathlib import Path
HERE = Path(__file__).resolve().parent.parent
Gb = pd.concat([pd.read_csv(f, keep_default_na=False, na_values=[""]) for f in sorted(glob.glob(str(HERE / "results/gbm_controls/raw_*.csv")))], ignore_index=True); Gb["frac"] = Gb.r_contrast / Gb.ceiling
Cx = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(str(HERE / "results/cortex_exploratory/raw_*.csv")))], ignore_index=True)
Nl = pd.read_csv(HERE / "results/cortex_exploratory/null_lowfrac_a1.0.csv"); rc = Cx[(Cx.control == "lowfrac") & (Cx.alpha == 1.0) & (Cx.design == "a_additive")][["gene_set", "variant", "donor", "fold", "ceiling"]].rename(columns={"ceiling": "ceil_real"})
Nl = Nl.merge(rc, on=["gene_set", "variant", "donor", "fold"], how="left"); Nl["frac"] = Nl.r_contrast / Nl.ceil_real; Cx["frac"] = Cx.frac
# ---- permuted-expression control, side by side
rows = []
def pc(tissue, scoring, unit, gs, real, null):
    r = dict(tissue=tissue, scoring=scoring, unit=unit, gene_set=gs, n_units=real.shape[0])
    for dn, t in (("a_additive", "a"), ("b_squares", "b"), ("c_squares_pairs", "c"), ("placebo", "placebo")):
        if dn in real.columns: r[f"real_frac_{t}"] = real[dn].mean(); r[f"null_frac_{t}"] = null[dn].mean(); r[f"null_r_{t}"] = null[dn + "_r"].mean() if dn + "_r" in null.columns else np.nan
    r["real_gain_after_sq"] = (real["c_squares_pairs"] - real["b_squares"]).mean(); r["null_gain_after_sq"] = (null["c_squares_pairs"] - null["b_squares"]).mean(); r["null_gain_units_positive"] = int(((null["c_squares_pairs"] - null["b_squares"]) > 0).sum()); rows.append(r)
G1 = Gb[(Gb.control == "lowfrac") & (Gb.alpha == 1.0)]
for (var, gs), x in G1.groupby(["variant", "gene_set"]):
    ex = {}
    for e in ("real", "null"):
        y = x[x.expr == e]; u = y.groupby(["patient", "design"]).agg(frac=("frac", "mean"), r=("r_contrast", "mean")).reset_index(); ex[e] = u.pivot(index="patient", columns="design", values="frac"); ex[e + "_r"] = u.pivot(index="patient", columns="design", values="r")
    nul = ex["null"].join(ex["null_r"].add_suffix("_r"))
    pc("GBM", var, "mean of 4 patients", gs, ex["real"], nul); pc("GBM", var, "SNU21 only", gs, ex["real"].loc[["SNU21"]], nul.loc[["SNU21"]])
    for p in ["SNU18", "SNU25", "SNU33"]: pc("GBM", var, p, gs, ex["real"].loc[[p]], nul.loc[[p]])
C1 = Cx[(Cx.control == "lowfrac") & (Cx.alpha == 1.0)]
for (var, gs), x in C1.groupby(["variant", "gene_set"]):
    if var not in ("fold_own", "fold_pooled", "lodo"): continue
    real = x.groupby(["donor", "design"]).frac.mean().unstack("design"); y = Nl[(Nl.variant == var) & (Nl.gene_set == gs)]; nf = y.groupby(["donor", "design"]).frac.mean().unstack("design"); nr = y.groupby(["donor", "design"]).r_contrast.mean().unstack("design").add_suffix("_r")
    pc("cortex neurons", var, "27 donors", gs, real, nf.join(nr))
PCt = pd.DataFrame(rows); PCt.to_csv(HERE / "results/permuted_control.csv", index=False)
# ---- gain with shuffled columns
out = []
def gtab(tissue, scoring, unit, key, T):
    gain = T["c_squares_pairs"] - T["b_squares"]; sh = T["c_shuf"] - T["b_squares"]; df = gain - sh   # real minus shuffled = c - c_shuf
    out.append(dict(tissue=tissue, scoring=scoring, unit=unit, **key, n_units=len(T), gain_mean=gain.mean(), gain_sd=gain.std(ddof=1), gain_positive=int((gain > 0).sum()), gain_shuffled_mean=sh.mean(), gain_shuffled_sd=sh.std(ddof=1), shuffled_positive=int((sh > 0).sum()),
                    difference_mean=df.mean(), difference_sd=df.std(ddof=1), difference_positive=int((df > 0).sum())))
for (ctrl, a, gs, var), x in Gb[Gb.expr == "real"].groupby(["control", "alpha", "gene_set", "variant"]):
    key = dict(control=ctrl, alpha=a, gene_set=gs)
    if var == "lopo": gtab("GBM", "lopo (whole held-out patient)", "4 patients", key, x.groupby(["patient", "design"]).frac.mean().unstack("design"))
    else:
        gtab("GBM", var, "4 patients (mean over folds and seeds)", key, x.groupby(["patient", "design"]).frac.mean().unstack("design"))
        s = x[x.patient == "SNU21"]; gtab("GBM", var, "SNU21 folds (5; mean over seeds)", key, s.groupby(["fold", "design"]).frac.mean().unstack("design"))
for (ctrl, a, gs, var), x in Cx.groupby(["control", "alpha", "gene_set", "variant"]):
    if var in ("fold_own", "fold_pooled", "lodo"): gtab("cortex neurons", var if var != "lodo" else "lodo (held-out donor)", "27 donors", dict(control=ctrl, alpha=a, gene_set=gs), x.groupby(["donor", "design"]).frac.mean().unstack("design"))
GT = pd.DataFrame(out); GT.to_csv(HERE / "results/gain_with_shuffled_control.csv", index=False)
pd.set_option("display.width", 250); print(PCt[PCt.gene_set.isin(["my63", "all140", "all348"])].round(4).to_string(index=False))
f = GT[(GT.control == "lowfrac") & (GT.alpha == 1.0) & (GT.gene_set.isin(["my63", "all140"]))]; print(f.round(4).to_string(index=False))

"""Regenerate the interim tables from the committed result tables (no SHERLOCK run needed): five-fold baselines, SHERLOCK fold-0 table, paired SHERLOCK-vs-linear comparisons, and
the additive-fraction-of-ceiling bar chart. SHERLOCK runs are read from results/sherlock_runs.csv (one row per run summary); if work/sherlock_variants/*/summary.json exist
(new runs of scripts/03_sherlock.py) the table is rebuilt from them and results/sherlock_runs.csv is rewritten.
Per-fold value = mean over seeds; tables report mean +- sd over the five folds.
Ceilings: SHERLOCK runs (scripts/03_sherlock.py) store the per-fold Spearman-Brown reliability in ceiling_sb; the score ceiling is its square root (sherlock_spatial.models.bound_from_reliability). Stored runs are re-scored this way
(per-fold ceiling on the held-out block, 30-cell floor, 20 halves: the stored predictions needed for the pooled out-of-fold ceiling are not available).
Usage: python scripts/09_aggregate.py"""
import json, glob
from pathlib import Path
import sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
HERE = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(HERE))
from sherlock_spatial.models import bound_from_reliability
OUT = HERE / "results"; OUT.mkdir(parents=True, exist_ok=True)
pd.set_option("display.width", 250)

# ---------- five-fold baselines (mean +- sd over folds 0-4)
bs = pd.read_csv(HERE / "results/baselines_fold_metrics_summary.csv")
bs["method_label"] = bs["method"] + np.where(bs["placebo"], " [shuffled neighborhoods]", "")
bs["effect_r"] = bs.apply(lambda r: f"{r.effect_r_mean:.2f} +- {r.effect_r_sd:.2f}", axis=1); bs["fraction_of_ceiling"] = bs.apply(lambda r: f"{r.frac_ceiling_mean:.2f} +- {r.frac_ceiling_sd:.2f}", axis=1)
t1 = bs.pivot(index="method_label", columns="control", values=["effect_r", "fraction_of_ceiling"]); t1.to_csv(OUT / "baselines_5fold.csv"); print(t1.to_string())

# ---------- SHERLOCK run summaries (one row per run)
rows = []
for f in glob.glob(str(HERE / "work/sherlock_variants/*/summary.json")):
    s = json.load(open(f)); s["dir"] = Path(f).parent.name; rows.append(s)
if rows:
    D = pd.DataFrame(rows); D = D[~D["dir"].str.contains("lopo")].copy()                                      # leave-one-patient-out runs are not aggregated here
    for c, d in (("seed", 0), ("mask", ""), ("test_r_label_level", np.nan), ("train_r_label_level", np.nan)):
        if c not in D: D[c] = d
    D["mask"] = D["mask"].fillna(""); D["seed"] = D["seed"].fillna(0).astype(int); D["gap"] = D["train_r"] - D["test_r"]; D["frac"] = D["test_r"] / D["ceiling_sb"]
    D.to_csv(OUT / "sherlock_runs.csv", index=False)
else:
    D = pd.read_csv(HERE / "results/sherlock_runs.csv", float_precision="round_trip"); D["mask"] = D["mask"].fillna("")
D["ceiling_bound"] = D["ceiling_sb"].map(bound_from_reliability); D["frac"] = D["test_r"] / D["ceiling_bound"]; D["test_r_fraction_of_ceiling"] = D["frac"]; D.to_csv(OUT / "sherlock_runs.csv", index=False)

VARIANTS = ["v1", "v1_placebo", "retune", "retune_placebo", "retune_dose", "retune_dose_placebo"]
# ---------- SHERLOCK runs on fold 0: v1 (summaries of the two untuned runs) and the variants
rows = []
for c in ("lowfrac", "avgcomp"):
    f = HERE / f"results/sherlock_v1_{c}.json"
    if f.exists():
        s = json.load(open(f)); rows.append(dict(variant="v1", control=c, placebo=False, best_val_epoch=np.nan, train_r=s["sherlock_effect_r_train"], val_r=np.nan, test_r=s["sherlock_effect_r_heldout"], ceiling=bound_from_reliability(s["noise_ceiling_spearman_brown"])))
for _, s in D[D["dir"].str.endswith("_rep0")].sort_values("dir").iterrows():   # fold 0, seed 0 only (later folds and seeds enter the paired comparisons below)
    if s["variant"] not in VARIANTS: continue
    rows.append(dict(variant=s["variant"], control=s["control"], placebo=s["placebo"], best_val_epoch=s["best_val_epoch"], train_r=s["train_r"], val_r=s["val_r_best"], test_r=s["test_r"], ceiling=s["ceiling_bound"]))
sh = pd.DataFrame(rows); sh["test_fraction_of_ceiling"] = sh["test_r"] / sh["ceiling"]; sh["train_minus_test"] = sh["train_r"] - sh["test_r"]
sh["variant"] = pd.Categorical(sh["variant"], VARIANTS, ordered=True); sh = sh.sort_values(["control", "variant"]); sh.to_csv(OUT / "sherlock_fold0.csv", index=False); print(sh.round(3).to_string(index=False))

# ---------- paired per-fold comparison with the linear models and between SHERLOCK variants (5 folds x 3 seeds)
bl = pd.read_csv(HERE / "results/baselines_fold_metrics_long.csv"); bl = bl[(bl.control == "lowfrac") & (~bl.placebo) & (bl.fold >= 0)]
lin = bl.pivot(index="fold", columns="method", values="effect_r")

def per_fold(variant, control="lowfrac", mask=""):
    d = D[(D.variant == variant) & (D.control == control) & (D["mask"] == mask) & D["fold"].notna()]
    return d.groupby("fold").agg(test_r=("test_r", "mean"), train_r=("train_r", "mean"), val_r=("val_r_best", "mean"), gap=("gap", "mean"), frac=("frac", "mean"), n_seeds=("seed", "nunique"), n_runs=("seed", "size"))
res = {}
for v in ("retune", "retune_set", "retune_dose", "v1"):
    pf = per_fold(v)
    if len(pf): res[v] = pf
cmp = []
for v, pf in res.items():
    for lname in ("linear on neighbor fractions", "linear on subtype + neighbor fractions", "cell-type (myeloid subtype) only"):
        diff = pf.test_r - lin.loc[pf.index, lname]; cmp.append(dict(sherlock=v, vs=lname, mean_diff=diff.mean(), sd_diff=diff.std(), folds_sherlock_higher=int((diff > 0).sum()), n_folds=len(diff)))
if "retune" in res and "retune_set" in res:
    idx = res["retune"].index.intersection(res["retune_set"].index); diff = res["retune_set"].loc[idx, "test_r"] - res["retune"].loc[idx, "test_r"]; gdiff = res["retune_set"].loc[idx, "gap"] - res["retune"].loc[idx, "gap"]
    cmp.append(dict(sherlock="retune_set", vs="retune (pair labels)", mean_diff=diff.mean(), sd_diff=diff.std(), folds_sherlock_higher=int((diff > 0).sum()), n_folds=len(diff)))
    cmp.append(dict(sherlock="retune_set", vs="retune: train-minus-test gap", mean_diff=gdiff.mean(), sd_diff=gdiff.std(), folds_sherlock_higher=int((gdiff > 0).sum()), n_folds=len(gdiff)))
C = pd.DataFrame(cmp); C.to_csv(OUT / "sherlock_paired_comparisons.csv", index=False); print(C.round(3).to_string(index=False))

# ---------- bar chart: additive-model fraction of noise ceiling by gene set, within SNU21 and leave-one-patient-out
# (reads results/f_items_summary.csv; control lowfrac, ridge alpha 1.0, metric frac_contrast; additive score = column score_a_mean of the gain_pairs_after_squares rows)
d = pd.read_csv(HERE / "results/f_items_summary.csv")
d = d[(d.control == "lowfrac") & (d.alpha == 1.0) & (d.metric == "frac_contrast") & (d.pair == "gain_pairs_after_squares")]
sets = [("all348", "348 (all)"), ("my63", "63 (myeloid-state)"), ("non285", "285 (other)")]
def val(setting, patient, g):
    r = d[(d.setting == setting) & (d.patient == patient) & (d.gene_set == g)]; assert len(r) == 1; return float(r.score_a_mean.iloc[0])
within = [val("within", "SNU21", g) for g, _ in sets]; lopo = [val("lopo", "all_heldout", g) for g, _ in sets]
x = np.arange(3); w = 0.38
plt.rcParams.update({"font.size": 11})
fig, ax = plt.subplots(figsize=(6.4, 4))
b1 = ax.bar(x - w / 2, within, w, color="#0072B2", label="within patient (SNU21)")
b2 = ax.bar(x + w / 2, lopo, w, color="#E69F00", label="leave-one-patient-out (mean of 4)")
for b in list(b1) + list(b2): ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 0.01, f"{b.get_height():.3f}", ha="center", fontsize=9)
ax.set_xticks(x); ax.set_xticklabels([l for _, l in sets]); ax.set_xlabel("gene set (number of genes)")
ax.set_ylabel("additive model, fraction of noise ceiling"); ax.set_ylim(0, 1.2); ax.legend(frameon=False, loc="upper center", ncol=2, fontsize=9)
ax.spines[["top", "right"]].set_visible(False); fig.tight_layout(); fig.savefig(HERE / "figures/additive_fraction_ceiling.png", dpi=200)
print(within, lopo)

print("DONE")

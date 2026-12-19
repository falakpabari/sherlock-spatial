"""Old vs new fraction of ceiling for every committed table: writes results/ceiling_change.csv (table, row_key, old_fraction, new_fraction, change, note) and prints the checks
(fractions above 1, gain sign changes, F6 decision inputs) used in results/ceiling_change.md. Old values are read from the git revision OLD (default origin/cortex-followup), never recomputed.
Usage: python scripts/10_ceiling_change.py [OLD_REV]"""
import io, subprocess, sys
from pathlib import Path
import numpy as np, pandas as pd
HERE = Path(__file__).resolve().parent.parent; OLD = sys.argv[1] if len(sys.argv) > 1 else "origin/cortex-followup"
def old(path): return pd.read_csv(io.StringIO(subprocess.run(["git", "show", f"{OLD}:{path}"], cwd=HERE, capture_output=True, text=True, check=True).stdout))
def new(path): return pd.read_csv(HERE / path)
OUTROWS = []; GAINROWS = []   # GAINROWS: (table, key, old_gain, new_gain) for sign checks
def add(table, df_old, df_new, keys, cols, note, gain=False, rowlabel=None):
    o = df_old.set_index(keys) if df_old is not None else None; n = df_new.set_index(keys)
    for col in cols:
        for k, v in n[col].items():
            if pd.isna(v) and (o is None or k not in o.index): continue
            ov = o[col].get(k, np.nan) if o is not None and k in o.index else np.nan
            if isinstance(ov, pd.Series): ov = ov.iloc[0]
            kk = "|".join(str(x) for x in (k if isinstance(k, tuple) else (k,))); key = f"{kk}|{col}" if len(cols) > 1 else kk
            OUTROWS.append(dict(table=table, row_key=key, old_fraction=ov, new_fraction=v, change=v - ov if not pd.isna(ov) else np.nan, note=note + ("" if not pd.isna(ov) else "; no old counterpart (new row)")))
            if gain: GAINROWS.append((table, key, ov, v))

# ---- 04 baselines
add("results/baselines_fold_metrics_summary.csv", old("results/baselines_fold_metrics_summary.csv"), new("results/baselines_fold_metrics_summary.csv"), ["control", "method", "placebo"], ["frac_ceiling_mean"],
    "mean fraction; old = mean over 5 folds of fold r / per-fold ceiling (30-cell floor, 20 halves, Spearman-Brown); new = pooled out-of-fold r / pooled ceiling (200-cell floor, 50 halves, sqrt Spearman-Brown)")
ol, nl = old("results/baselines_fold_metrics_long.csv"), new("results/baselines_fold_metrics_long.csv")
add("results/baselines_fold_metrics_long.csv", ol, nl, ["control", "fold", "method", "placebo"], ["effect_r_fraction_of_ceiling"], "fold rows: old per-fold r / per-fold ceiling; new fold r on pooled labels / pooled ceiling; fold -1 = pooled out-of-fold")
# ---- 05 f items
so, sn = old("results/f_items_summary.csv"), new("results/f_items_summary.csv")
so = so[so.setting != "november_sherlock_run_before_decision"]; sn = sn[sn.setting != "november_sherlock_run_before_decision"]
def models(S):
    d = S[S.pair == "gain_pairs_after_squares"].copy(); out = []
    for (c, g, a, m, st, p), x in d.groupby(["control", "gene_set", "alpha", "metric", "setting", "patient"]):
        x = x.iloc[0]; out += [(c, g, a, m, st, p, "a_additive", x.score_a_mean), (c, g, a, m, st, p, "b_squares", x.score_lo_mean), (c, g, a, m, st, p, "c_squares_pairs", x.score_hi_mean)]
    return pd.DataFrame(out, columns=["control", "gene_set", "alpha", "metric", "setting", "patient", "model", "score"])
K = ["control", "gene_set", "alpha", "metric", "setting", "patient", "model"]
add("results/f_items_summary.csv (model fractions)", models(so), models(sn), K, ["score"], "GBM; within = mean over patient folds/seeds (old: per-fold ceiling; new: pooled out-of-fold r / pooled ceiling, mean over seeds); lopo = whole held-out patient, same labels (30-cell floor), matched bound")
def gains(S, col="gain_mean"):
    d = S[S.pair.isin(["gain_pairs_after_squares", "gain_squares", "gain_pairs_vs_additive"])]; return d.rename(columns={col: "gain"})[["control", "gene_set", "alpha", "metric", "setting", "patient", "pair", "gain"]]
GK = ["control", "gene_set", "alpha", "metric", "setting", "patient", "pair"]
add("results/f_items_summary.csv (gains)", gains(so), gains(sn), GK, ["gain"], "GBM gain in fraction units; within: mean over folds of (fold r_hi - fold r_lo) / ceiling, as used for F6 fold counts", gain=True)
gp = gains(sn[(sn.setting == "within")], "gain_pooled"); add("results/f_items_summary.csv (pooled gains)", gains(so[so.setting == "within"]), gp, GK, ["gain"], "within: new value = difference of pooled out-of-fold scores (the reported score difference); old = committed gain", gain=True)
add("results/f_items.csv", old("results/f_items.csv"), new("results/f_items.csv").query("setting != 'within_pooled'"), ["control", "gene_set", "design", "alpha", "setting", "patient", "fold", "seed"], ["frac_contrast", "frac_pooled"],
    "single fold x seed (within) or held-out patient (lopo); within: new = fold r on pooled labels / pooled ceiling")
pp = new("results/f_items.csv").query("setting == 'within_pooled'"); add("results/f_items.csv (pooled out-of-fold rows)", None, pp, ["control", "gene_set", "design", "alpha", "setting", "patient", "fold", "seed"], ["frac_contrast", "frac_pooled"], "pooled out-of-fold score per patient x seed (new setting)")
# ---- 06 nuclear
no_, nn_ = old("results/f_nuclear.csv"), new("results/f_nuclear.csv")
add("results/f_nuclear.csv", no_, nn_, ["gene_set", "matrix", "model"], ["fraction_of_ceiling_mean", "fraction_pooled_mean"], "SNU21 nuclear refit; new = pooled out-of-fold score mean over seeds")
add("results/f_nuclear.csv (gains)", no_, nn_, ["gene_set", "matrix", "model"], ["pairwise_gain_mean"], "gain in fraction units (fold-level, as F6)", gain=True)
# ---- 08 SEA-AD
def seaad(S, tag):
    f = S[S.model.isin(["a_additive", "b_squares", "c_squares_pairs"])]; g = S[S.model.str.startswith("gain")]; return f, g
for path, keys in (("results/f_items_seaad.csv", ["focal_type", "control", "gene_set", "model", "scope"]), ("results/followup/f_items_seaad_followup.csv", ["focal_type", "control", "alpha", "gene_set", "model", "scope"]),
                   ("results/followup/f_items_seaad_followup_heldonce.csv", ["focal_type", "control", "alpha", "gene_set", "model", "scope"])):
    so_, sn_ = old(path), new(path); fo, go = seaad(so_, "o"); fn, gn = seaad(sn_, "n")
    nt = "SEA-AD; within donor: old = mean over donors x folds of fold r / per-fold ceiling" + (" (08_seaad.py, 30-cell floor, 20 halves)" if "followup" not in path else " (stage D pooled out-of-fold, Spearman-Brown reliability)") + "; new = pooled out-of-fold r / pooled ceiling (200-cell floor, 50 halves, sqrt Spearman-Brown), one value per donor; LODO = whole held-out donor, 200-cell floor"
    add(path, fo, fn, keys, ["frac_ceiling_mean"], nt); add(path + " (gains)", go, gn, keys, ["gain_mean"], nt, gain=True)
for path in ("results/followup/f_items_seaad_followup_per_donor.csv", "results/followup/f_items_seaad_followup_per_donor_heldonce.csv"):
    add(path, old(path), new(path), ["control", "alpha", "gene_set", "scope", "gain", "donor"], ["value"], "per-donor gain in fraction units", gain=True)
for path in ("results/followup/f_items_seaad_followup_folds.csv", "results/followup/f_items_seaad_followup_folds_heldonce.csv"):
    add(path, old(path), new(path), ["control", "alpha", "gene_set", "design", "setting", "donor", "fold"], ["frac_contrast"], "per donor x design score (stage D)")
# ---- 03 (not regenerated): stored runs re-scored, in 09
rf_o, rf_n = old("results/sherlock_fold0.csv"), new("results/sherlock_fold0.csv")
add("results/sherlock_fold0.csv", rf_o, rf_n, ["control", "variant", "placebo"], ["test_fraction_of_ceiling"], "RE-SCORED only (scripts/03_sherlock.py not run here): stored test r / sqrt(stored per-fold Spearman-Brown ceiling); per-fold ceiling, 30-cell floor, 20 halves, NOT pooled out-of-fold (stored predictions not available)")
ro, rn = old("results/sherlock_runs.csv"), new("results/sherlock_runs.csv")
add("results/sherlock_runs.csv", ro, rn, ["dir"], ["frac"], "RE-SCORED only (as sherlock_fold0.csv): test r / sqrt(ceiling_sb)")
import json
for c in ("lowfrac", "avgcomp"):
    j = json.load(open(HERE / f"results/sherlock_v1_{c}.json")); OUTROWS.append(dict(table=f"results/sherlock_v1_{c}.json", row_key="sherlock_effect_r_fraction_of_ceiling", old_fraction=j["sherlock_effect_r_fraction_of_ceiling"],
        new_fraction=j["sherlock_effect_r_heldout"] / np.sqrt(j["noise_ceiling_spearman_brown"]), change=np.nan, note="RE-SCORED only in this table (json from 03 left as stored): heldout r / sqrt(noise_ceiling_spearman_brown)"))
C = pd.DataFrame(OUTROWS); C["change"] = C.new_fraction - C.old_fraction; C.to_csv(HERE / "results/ceiling_change.csv", index=False)
print("rows", len(C), "rows with an old value", int(C.old_fraction.notna().sum()), "rows changed (|change| > 1e-9)", int((C.change.abs() > 1e-9).sum()))
print(C.groupby("table").agg(n=("row_key", "size"), n_old=("old_fraction", lambda x: int(x.notna().sum())), mean_change=("change", "mean"), min_change=("change", "min"), max_change=("change", "max")).round(4).to_string())
# ---- checks
g = pd.DataFrame(GAINROWS, columns=["table", "row_key", "old", "new"]); g = g[g.old.notna() & g.new.notna()]; flip = g[(np.sign(g.old) != np.sign(g.new)) & ((g.old.abs() > 1e-12) | (g.new.abs() > 1e-12))]
print("\nGAIN ROWS compared", len(g), "sign flips", len(flip)); print(flip.to_string(index=False) if len(flip) else "none")
fr = C[~C.table.str.contains("gains|pooled gains")]; fr = fr[~C.row_key.str.contains("gain")]; over = fr[fr.new_fraction > 1.0 + 1e-12]
print("\nFRACTIONS > 1 (new)", len(over), "of", len(fr)); print(over.groupby("table").agg(n=("row_key", "size"), max=("new_fraction", "max")).to_string())
over_old = fr[fr.old_fraction > 1.0 + 1e-12]; print("FRACTIONS > 1 (old)", len(over_old)); print(over_old.groupby("table").agg(n=("row_key", "size"), max=("old_fraction", "max")).to_string())

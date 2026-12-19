"""Old vs new fraction of ceiling for every committed table: writes results/ceiling_change.csv (table, row_key, old_fraction, sqrt_only_fraction, sqrt_pooled_fraction, change_sqrt_only, change_pooled, note) and prints the checks
(fractions above 1, gain sign changes, F6 decision inputs) used in results/ceiling_change.md. old = committed on the git revision OLD (default origin/cortex-followup); sqrt_only = the per-fold design as submitted (own ceiling, 30-cell floor, 20 halves) with only the ceiling replaced by its square root (results/); sqrt_pooled = pooled out-of-fold design with the matched bound (results/pooled_probation/, on probation, not used by the paper).
Usage: python scripts/10_ceiling_change.py [OLD_REV]"""
import io, subprocess, sys
from pathlib import Path
import numpy as np, pandas as pd
HERE = Path(__file__).resolve().parent.parent; OLD = sys.argv[1] if len(sys.argv) > 1 else "origin/cortex-followup"
def old(path): return pd.read_csv(io.StringIO(subprocess.run(["git", "show", f"{OLD}:{path}"], cwd=HERE, capture_output=True, text=True, check=True).stdout))
def new(path): return pd.read_csv(HERE / path)
def pool(path):
    q = path.replace("results/followup/", "results/pooled_probation/followup_stageD/") if path.startswith("results/followup/") else path.replace("results/", "results/pooled_probation/", 1)
    try: return pd.read_csv(HERE / q)
    except FileNotFoundError: return None
OUTROWS = []; GAINROWS = []   # GAINROWS: (table, key, old_gain, sqrt_only_gain, pooled_gain)
def keyed(df, keys, col): return None if df is None else {tuple(str(x) for x in k) if isinstance(k, tuple) else (str(k),): v for k, v in df.set_index(keys)[col].items()}
def add(table, df_old, df_sq, df_pool, keys, cols, note, gain=False):
    for col in cols:
        o, q, pl = keyed(df_old, keys, col), keyed(df_sq, keys, col), keyed(df_pool, keys, col); allk = list(dict.fromkeys([*(o or {}), *(q or {}), *(pl or {})]))
        for k in allk:
            ov, qv, pv = (o or {}).get(k, np.nan), (q or {}).get(k, np.nan), (pl or {}).get(k, np.nan)
            if pd.isna(ov) and pd.isna(qv) and pd.isna(pv): continue
            key = "|".join(k) + (f"|{col}" if len(cols) > 1 else ""); OUTROWS.append(dict(table=table, row_key=key, old_fraction=ov, sqrt_only_fraction=qv, sqrt_pooled_fraction=pv, note=note))
            if gain: GAINROWS.append((table, key, ov, qv, pv))
SQ = "sqrt_only = same folds, own per-fold ceiling, same floors and halves, ceiling replaced by its square root; sqrt_pooled = pooled out-of-fold r / pooled ceiling (200-cell floor, 50 halves)"
# ---- 04 baselines
t = "results/baselines_fold_metrics_summary.csv"; add(t, old(t), new(t), pool(t), ["control", "method", "placebo"], ["frac_ceiling_mean"], "mean fraction over 5 folds (sqrt_pooled: pooled out-of-fold); " + SQ)
t = "results/baselines_fold_metrics_long.csv"; add(t, old(t), new(t), pool(t), ["control", "fold", "method", "placebo"], ["effect_r_fraction_of_ceiling"], "fold rows; sqrt_pooled fold -1 = pooled out-of-fold")
# ---- 05 f items
t = "results/f_items_summary.csv"; so, sn, sp = old(t), new(t), pool(t)
def nov(S): return S[S.setting != "november_sherlock_run_before_decision"]
so, sn, sp = nov(so), nov(sn), nov(sp)
def models(S):
    d = S[S.pair == "gain_pairs_after_squares"].copy(); out = []
    for (c, g, a, m, st, p), x in d.groupby(["control", "gene_set", "alpha", "metric", "setting", "patient"]):
        x = x.iloc[0]; out += [(c, g, a, m, st, p, "a_additive", x.score_a_mean), (c, g, a, m, st, p, "b_squares", x.score_lo_mean), (c, g, a, m, st, p, "c_squares_pairs", x.score_hi_mean)]
    return pd.DataFrame(out, columns=["control", "gene_set", "alpha", "metric", "setting", "patient", "model", "score"])
K = ["control", "gene_set", "alpha", "metric", "setting", "patient", "model"]
add(t + " (model fractions)", models(so), models(sn), models(sp), K, ["score"], "GBM model fractions; within = mean over folds (old, sqrt_only) or pooled out-of-fold (sqrt_pooled); lopo = whole held-out patient. " + SQ)
def gains(S, col="gain_mean"): return S[S.pair.isin(["gain_pairs_after_squares", "gain_squares", "gain_pairs_vs_additive"])].rename(columns={col: "gain"})[["control", "gene_set", "alpha", "metric", "setting", "patient", "pair", "gain"]]
GK = ["control", "gene_set", "alpha", "metric", "setting", "patient", "pair"]
add(t + " (gains)", gains(so), gains(sn), gains(sp), GK, ["gain"], "GBM gain in fraction units (within: fold-level mean; sqrt_pooled: fold r / pooled ceiling)", gain=True)
add(t + " (pooled-score gains)", gains(so[so.setting == "within"]), None, gains(sp[sp.setting == "within"], "gain_pooled"), GK, ["gain"], "within: sqrt_pooled value = difference of the pooled out-of-fold scores", gain=True)
t = "results/f_items.csv"; keys = ["control", "gene_set", "design", "alpha", "setting", "patient", "fold", "seed"]
fp = pool(t); add(t, old(t), new(t), fp[fp.setting != "within_pooled"], keys, ["frac_contrast", "frac_pooled"], "single fold x seed (within) or held-out patient (lopo); sqrt_pooled within = fold r on pooled labels / pooled ceiling")
add(t + " (pooled out-of-fold rows)", None, None, fp[fp.setting == "within_pooled"], keys, ["frac_contrast", "frac_pooled"], "pooled out-of-fold score per patient x seed (probation only)")
# ---- 06 nuclear
t = "results/f_nuclear.csv"; add(t, old(t), new(t), pool(t), ["gene_set", "matrix", "model"], ["fraction_of_ceiling_mean", "fraction_pooled_mean"], "SNU21 nuclear refit. " + SQ)
add(t + " (gains)", old(t), new(t), pool(t), ["gene_set", "matrix", "model"], ["pairwise_gain_mean"], "gain in fraction units (fold-level)", gain=True)
# ---- 08 SEA-AD and stage D
def seaad(S): return S[S.model.isin(["a_additive", "b_squares", "c_squares_pairs"])], S[S.model.str.startswith("gain")]
for path, keys_ in (("results/f_items_seaad.csv", ["focal_type", "control", "gene_set", "model", "scope"]), ("results/followup/f_items_seaad_followup.csv", ["focal_type", "control", "alpha", "gene_set", "model", "scope"]), ("results/followup/f_items_seaad_followup_heldonce.csv", ["focal_type", "control", "alpha", "gene_set", "model", "scope"])):
    so_, sn_, sp_ = old(path), (new(path) if path == "results/f_items_seaad.csv" else None), pool(path); fo, go = seaad(so_); fq, gq = seaad(sn_) if sn_ is not None else (None, None); fp_, gp_ = seaad(sp_)
    nt = "SEA-AD; within donor: old/sqrt_only = mean over donor folds (08_seaad.py per-fold; 30-cell floor, 20 halves)" if sn_ is not None else "SEA-AD stage D is a stitched out-of-fold design by construction: no sqrt_only counterpart; sqrt_pooled = rerun with the matched bound (probation)"
    add(path, fo, fq, fp_, keys_, ["frac_ceiling_mean"], nt); add(path + " (gains)", go, gq, gp_, keys_, ["gain_mean"], nt, gain=True)
for path in ("results/followup/f_items_seaad_followup_per_donor.csv", "results/followup/f_items_seaad_followup_per_donor_heldonce.csv"):
    add(path, old(path), None, pool(path), ["control", "alpha", "gene_set", "scope", "gain", "donor"], ["value"], "stage D per-donor gain (stitched design; probation only)", gain=True)
for path in ("results/followup/f_items_seaad_followup_folds.csv", "results/followup/f_items_seaad_followup_folds_heldonce.csv"):
    add(path, old(path), None, pool(path), ["control", "alpha", "gene_set", "design", "setting", "donor", "fold"], ["frac_contrast"], "stage D per donor x design score (stitched design; probation only)")
# ---- 03 (not regenerated): stored runs re-scored, in 09
t = "results/sherlock_fold0.csv"; add(t, old(t), new(t), None, ["control", "variant", "placebo"], ["test_fraction_of_ceiling"], "RE-SCORED only (scripts/03_sherlock.py not run here): stored test r / sqrt(stored per-fold Spearman-Brown ceiling); this IS the sqrt_only scoring (per-fold ceiling, 30-cell floor, 20 halves)")
t = "results/sherlock_runs.csv"; add(t, old(t), new(t), None, ["dir"], ["frac"], "RE-SCORED only: test r / sqrt(ceiling_sb)")
import json
for c in ("lowfrac", "avgcomp"):
    j = json.load(open(HERE / f"results/sherlock_v1_{c}.json")); OUTROWS.append(dict(table=f"results/sherlock_v1_{c}.json", row_key="sherlock_effect_r_fraction_of_ceiling", old_fraction=j["sherlock_effect_r_fraction_of_ceiling"], sqrt_only_fraction=j["sherlock_effect_r_heldout"] / np.sqrt(j["noise_ceiling_spearman_brown"]), sqrt_pooled_fraction=np.nan, note="RE-SCORED only in this table (json from 03 left as stored): heldout r / sqrt(noise_ceiling_spearman_brown)"))
C = pd.DataFrame(OUTROWS); C["change_sqrt_only"] = C.sqrt_only_fraction - C.old_fraction; C["change_pooled"] = C.sqrt_pooled_fraction - C.old_fraction
C = C[["table", "row_key", "old_fraction", "sqrt_only_fraction", "sqrt_pooled_fraction", "change_sqrt_only", "change_pooled", "note"]]; C.to_csv(HERE / "results/ceiling_change.csv", index=False)
print("rows", len(C), "with old", int(C.old_fraction.notna().sum()), "with sqrt_only", int(C.sqrt_only_fraction.notna().sum()), "sqrt_only changed vs old", int((C.change_sqrt_only.abs() > 1e-9).sum()), "with pooled", int(C.sqrt_pooled_fraction.notna().sum()))
print(C.groupby("table").agg(n=("row_key", "size"), mean_chg_sqrt=("change_sqrt_only", "mean"), mean_chg_pooled=("change_pooled", "mean")).round(4).to_string())
g = pd.DataFrame(GAINROWS, columns=["table", "row_key", "old", "sq", "pool"])
for nm in ("sq", "pool"):
    x = g[g.old.notna() & g[nm].notna()]; flip = x[(np.sign(x.old) != np.sign(x[nm])) & ((x.old.abs() > 1e-12) | (x[nm].abs() > 1e-12))]
    print(f"\nGAIN ROWS compared old vs {nm}:", len(x), "sign flips", len(flip)); print(flip.to_string(index=False) if len(flip) else "none")
fr = C[~C.table.str.contains("gains") & ~C.row_key.str.contains("gain")]
for col in ("old_fraction", "sqrt_only_fraction", "sqrt_pooled_fraction"):
    over = fr[fr[col] > 1 + 1e-12]; print(f"\nFRACTIONS > 1 ({col}):", len(over), "of", int(fr[col].notna().sum()), "max", over[col].max() if len(over) else None); print(over.groupby("table").agg(n=("row_key", "size"), max=(col, "max")).to_string() if len(over) else "")
    if col == "sqrt_only_fraction" and len(over): print(over[["table", "row_key", col]].to_string(index=False))

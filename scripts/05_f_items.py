"""Does the pairwise-interaction term survive, with the score on a per-gene-mean-subtracted ("contrast") scale and on three gene sets?
Models (ridge, alpha fixed at 1.0 in advance as in the November linear suite; 0.1 is a sensitivity check), each fitted on log2 CPM per cell, design = the 9 non-myeloid neighbor-type fractions:
  a additive; b additive + squared single-type fractions; c additive + squares + all 36 pairwise products.
Effects: mean expression of cells with a label minus mean of control (NTC) cells, on held-out cells. Contrast r: subtract each gene's mean over labels, then Pearson r over the flattened
labels x genes matrix (observed vs predicted). Pooled r: same without the subtraction (the November metric). Score = r / ceiling, ceiling = sqrt(2 rho / (1 + rho)) (sherlock_spatial.models.ceiling_bound, rho = mean split-half r of the SAME
metric on the SAME gene set, 50 random halves). Within patient: the 5 block folds are stitched into one out-of-fold prediction per cell (several folds: averaged; never held: excluded); r and the ceiling are computed on those pooled cells
(labels with >= 200 cells; setting within_pooled = the reported score); setting within = per-fold r on the pooled labels / the pooled ceiling (F6 fold counts). Leave-one-patient-out: whole held-out patient, labels with >= 30 cells. Gene sets: all 348, 63 myeloid-state, 285 non-myeloid.
Evaluation: within patient (spatialkit block holdout, 5 x 5 tiles, 20 percent, repeats 0..4, seeds 0..2; all sections of a patient, tiles drawn per section) and leave-one-patient-out.
Usage: python scripts/05_f_items.py [--quick] [--seeds 0,1,2] [--gene-sets all348,my63,non285] [--controls lowfrac,avgcomp] [--alphas 1.0,0.1]"""
import sys, argparse, time, warnings
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad
from scipy.stats import ttest_rel
from sklearn.linear_model import Ridge
warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(HERE))
from spatialkit.holdout import holdout_block
from sherlock_spatial.data import INPUT, MYELOID_63, SPILLOVER_285, lcpm
from sherlock_spatial.models import design, effects, flat_r, cen, ceilings, within_patient, write_coverage

ap = argparse.ArgumentParser(); ap.add_argument("--quick", action="store_true"); ap.add_argument("--pooled", action="store_true", help="pooled out-of-fold scoring (on probation, NOT used by the paper); writes to results/pooled_probation"); ap.add_argument("--seeds", default="0,1,2"); ap.add_argument("--gene-sets", default="all348,my63,non285")
ap.add_argument("--outdir", default=None, help="write tables and figures here instead of results and figures"); ap.add_argument("--controls", default="lowfrac,avgcomp"); ap.add_argument("--alphas", default="1.0,0.1"); args = ap.parse_args()
POOLED = args.pooled; NH = 50 if POOLED else 20   # default = per-fold scoring on each fold's own held-out cells (30-cell floor, 20 halves) with the matched bound sqrt(2rho/(1+rho))
SEEDS = [int(s) for s in args.seeds.split(",")]; GSETS = args.gene_sets.split(","); CONTROLS = args.controls.split(","); ALPHAS = [float(a) for a in args.alphas.split(",")]
PATIENTS = ["SNU21", "SNU18", "SNU25", "SNU33"]; NREP = 5; MIN_HELD = 30; NT = ("myeloid", "microglia"); DESIGNS = ["a_additive", "b_squares", "c_squares_pairs"]
if args.quick: SEEDS = SEEDS[:1]; NREP = 2; PATIENTS = ["SNU21"]; CONTROLS = CONTROLS[:1]; ALPHAS = ALPHAS[:1]
OUT = Path(args.outdir) if args.outdir else (HERE / "work/quick") if args.quick else (HERE / "results/pooled_probation") if POOLED else (HERE / "results"); OUT.mkdir(parents=True, exist_ok=True); FIG = Path(args.outdir) if args.outdir else (HERE / "work/quick") if args.quick else (HERE / "results/pooled_probation/figures") if POOLED else (HERE / "figures"); FIG.mkdir(parents=True, exist_ok=True)
T0 = time.time()

if not INPUT.exists(): sys.exit(f"Missing input {INPUT}. Set SPATIAL_INPUT to spatial_input_myeloid.h5ad (built by scripts/02_build_input.py or downloaded, see docs/DATA.md; not committed, about 164 MB).")
A_all = ad.read_h5ad(INPUT); genes = np.array(A_all.var_names); types = list(A_all.uns["neighbor_types"]); nm = [i for i, t in enumerate(types) if t not in NT]
g63 = pd.read_csv(MYELOID_63)["gene"].tolist(); g285 = pd.read_csv(SPILLOVER_285)["gene"].tolist()
assert len(g63) == 63 and len(g285) == 285 and not set(g63) & set(g285) and set(g63) | set(g285) == set(genes), "gene sets must partition the 348 panel genes"
GS = {"all348": np.ones(len(genes), bool), "my63": np.isin(genes, g63), "non285": np.isin(genes, g285)}; GSETS = [g for g in GSETS if g in GS]

def run_fold(Y, F, lab, train, held, setting, patient, fold, seed, ctrl, ceil_seed, rows):
    labh = lab[held]; nh = pd.Series(labh).value_counts(); keep = [l for l in nh.index if l != "NTC" and nh[l] >= MIN_HELD]
    if "NTC" not in nh.index or len(keep) < 3: print("skip fold", setting, patient, fold, seed, "labels", len(keep), flush=True); return
    Yh = Y[held]; Eo = effects(Yh, labh, keep); cl = ceilings(Yh, labh, keep, np.random.default_rng(ceil_seed), {g: GS[g] for g in GSETS}, n=NH)
    for dn in DESIGNS:
        X = design(F, dn)
        for alpha in ALPHAS:
            P = Ridge(alpha=alpha).fit(X[train], Y[train]).predict(X[held]); Ep = effects(P, labh, keep)
            for g in GSETS:
                m = GS[g]; rc = flat_r(cen(Ep[:, m]), cen(Eo[:, m])); rp = flat_r(Ep[:, m], Eo[:, m]); cc, cp = cl[g]
                rows.append(dict(control=ctrl, gene_set=g, design=dn, alpha=alpha, setting=setting, patient=patient, fold=fold, seed=seed, n_labels=len(keep), r_contrast=rc, r_pooled=rp,
                                 ceiling_contrast=cc, ceiling_pooled=cp, frac_contrast=rc / cc, frac_pooled=rp / cp))

rows = []; covrows = []
for ctrl in CONTROLS:
    A = A_all[A_all.obs[f"pert_{ctrl}"] != "drop"]; keepmask = (A_all.obs[f"pert_{ctrl}"] != "drop").values
    lab = A.obs[f"pert_{ctrl}"].astype(str).values; Y = lcpm(A.X.toarray().astype(np.float64)); F = A.obsm["neighbor_fractions"][:, nm]
    pat = A.obs["patient"].astype(str).values; sec = A_all.obs["section"].astype(str).values; xy = A_all.obsm["spatial"]
    if not POOLED:   # default: per fold, each fold scored on its own held-out cells with its own ceiling (as submitted; only the ceiling is the matched bound)
        for p in PATIENTS:
            for seed in SEEDS:
                for rep in range(NREP):
                    held_all = np.zeros(A_all.n_obs, bool)
                    for s in sorted(set(sec[(A_all.obs["patient"].astype(str).values == p)])): ms = (sec == s); held_all[ms] = holdout_block(xy[ms], rep, grid=5, fraction=0.2, seed=seed)
                    held = held_all[keepmask]; train = (pat == p) & ~held; held = held & (pat == p)
                    run_fold(Y, F, lab, train, held, "within", p, rep, seed, ctrl, rep + 1000 * seed, rows)
            print(f"[{time.time() - T0:.0f}s] within done {ctrl} {p}", flush=True)
    else:
        names = sorted(set(lab) - {"NTC"}); nl = len(names); mp = {n: i for i, n in enumerate(names)}; mp["NTC"] = nl; lint = np.array([mp[x] for x in lab])
        for p in PATIENTS:
            ii = np.where(pat == p)[0]
            for seed in SEEDS:
                holds = []
                for rep in range(NREP):
                    held_all = np.zeros(A_all.n_obs, bool)
                    for s in sorted(set(sec[(A_all.obs["patient"].astype(str).values == p)])): ms = (sec == s); held_all[ms] = holdout_block(xy[ms], rep, grid=5, fraction=0.2, seed=seed)
                    holds.append(held_all[keepmask][ii])
                cov = within_patient(Y[ii], F[ii], lint[ii], nl, holds, DESIGNS, ALPHAS, {g: GS[g] for g in GSETS}, 1000 * seed + 17, dict(control=ctrl, patient=p, seed=seed), rows)
                covrows.append(dict(control=ctrl, donor=p, seed=seed, **cov))
            print(f"[{time.time() - T0:.0f}s] within done {ctrl} {p}", flush=True)
    if not args.quick:
        for p in PATIENTS:
            test = pat == p; run_fold(Y, F, lab, ~test, test, "lopo", p, 0, -1, ctrl, 7, rows); print(f"[{time.time() - T0:.0f}s] lopo done {ctrl} {p}", flush=True)
R = pd.DataFrame(rows); R.to_csv(OUT / "f_items.csv", index=False)
if POOLED and not args.quick and not args.outdir: write_coverage(OUT / "ceiling_coverage.csv", "GBM", covrows)

if POOLED: san = "NOTE: pooled out-of-fold scoring (probation, not used by the paper); see results/ceiling_change.md."
else:
    old = pd.read_csv(HERE / "results/linear_suite_folds_metrics.csv"); o = old[(old.control == "lowfrac") & (old["mask"] == "none") & (old.fold == 0) & (old.model == "additive: fractions") & (old.alpha == 1.0)].iloc[0]
    n = R[(R.control == "lowfrac") & (R.setting == "within") & (R.patient == "SNU21") & (R.fold == 0) & (R.seed == 0) & (R.design == "a_additive") & (R.alpha == 1.0) & (R.gene_set == "all348")].iloc[0]
    san = (f"SANITY (SNU21 fold 0 lowfrac additive alpha 1.0, 348 genes): pooled r new {n.r_pooled:.5f} vs November {o.effect_r:.5f} (diff {abs(n.r_pooled - o.effect_r):.1e}); "
           f"pooled ceiling new (sqrt) {n.ceiling_pooled:.5f} vs sqrt of November Spearman-Brown {np.sqrt(o.ceiling):.5f} (diff {abs(n.ceiling_pooled - np.sqrt(o.ceiling)):.1e}); "
           f"{'PASS' if abs(n.r_pooled - o.effect_r) < 1e-3 and abs(n.ceiling_pooled - np.sqrt(o.ceiling)) < 1e-3 else 'FAIL'}")
print(san, flush=True)

# ---------------- summary
PAIRS = [("c_squares_pairs", "b_squares", "gain_pairs_after_squares"), ("b_squares", "a_additive", "gain_squares"), ("c_squares_pairs", "a_additive", "gain_pairs_vs_additive")]
srows = []
for (ctrl, gname, alpha), d in R.groupby(["control", "gene_set", "alpha"]):
    for metric in ("frac_contrast", "frac_pooled"):
        W = d[d.setting == "within"].groupby(["patient", "design", "fold"])[metric].mean().unstack("design")   # fold value = mean over seeds (per-fold r / pooled ceiling)
        PW = d[d.setting == "within_pooled"].groupby(["patient", "design"])[metric].mean().unstack("design") if POOLED else W.groupby(level=0).mean()   # pooled mode: pooled out-of-fold r / pooled ceiling; default: mean over folds
        L = d[d.setting == "lopo"].set_index(["patient", "design"])[metric].unstack("design")
        for hi, lo, pname in PAIRS:
            for p in sorted(set(W.index.get_level_values(0))):
                v = (W.loc[p][hi] - W.loc[p][lo]).values; t = ttest_rel(W.loc[p][hi].values, W.loc[p][lo].values) if len(v) >= 3 else (np.nan, np.nan)
                srows.append(dict(control=ctrl, gene_set=gname, alpha=alpha, metric=metric, setting="within", patient=p, pair=pname, gain_mean=v.mean(), gain_sd=v.std(ddof=1) if len(v) > 1 else np.nan,
                                  positive_folds=int((v > 0).sum()), n_folds=len(v), paired_t=t[0], p=t[1], score_hi_mean=PW.loc[p][hi], score_lo_mean=PW.loc[p][lo], score_a_mean=PW.loc[p]["a_additive"], gain_pooled=(PW.loc[p][hi] - PW.loc[p][lo]) if POOLED else np.nan))
            if len(L):
                v = (L[hi] - L[lo]).values
                for p, x in zip(L.index, v): srows.append(dict(control=ctrl, gene_set=gname, alpha=alpha, metric=metric, setting="lopo", patient=p, pair=pname, gain_mean=x, gain_sd=np.nan, positive_folds=int(x > 0), n_folds=1,
                                                              paired_t=np.nan, p=np.nan, score_hi_mean=L.loc[p][hi], score_lo_mean=L.loc[p][lo], score_a_mean=L.loc[p]["a_additive"]))
                srows.append(dict(control=ctrl, gene_set=gname, alpha=alpha, metric=metric, setting="lopo", patient="all_heldout", pair=pname, gain_mean=v.mean(), gain_sd=v.std(ddof=1), positive_folds=int((v > 0).sum()), n_folds=len(v),
                                  paired_t=np.nan, p=np.nan, score_hi_mean=L[hi].mean(), score_lo_mean=L[lo].mean(), score_a_mean=L["a_additive"].mean()))
S = pd.DataFrame(srows)
nov = pd.read_csv(HERE / "results/sherlock_paired_comparisons.csv"); nv = nov[(nov.sherlock == "retune_set") & (nov.vs == "retune (pair labels)")].iloc[0]
S = pd.concat([S, pd.DataFrame([dict(control="lowfrac", gene_set="all348", alpha=np.nan, metric="effect_r (pooled, not a fraction of ceiling)", setting="november_sherlock_run_before_decision", patient="SNU21", pair="SHERLOCK set-composition (retune_set) minus pair-label SHERLOCK (retune)",
          gain_mean=nv.mean_diff, gain_sd=nv.sd_diff, positive_folds=int(nv.folds_sherlock_higher), n_folds=int(nv.n_folds), paired_t=np.nan, p=np.nan)])], ignore_index=True)
S.to_csv(OUT / "f_items_summary.csv", index=False)

# ---------------- decision (lowfrac, alpha 1.0, 63 genes, contrast score, gain after squares = c minus b)
def pick(**k):
    m = np.ones(len(S), bool)
    for a, b in k.items(): m &= (S[a] == b).values
    return S[m]
lines = [san, "", "F6 decision rule: the interaction (pairwise-product) term survives if the gain after squares (score c minus score b; score = contrast r / contrast ceiling, 63 myeloid-state genes, lowfrac controls, ridge alpha 1.0)",
         "is positive in all 5 folds within patient SNU21 (fold = mean over seeds) AND positive in at least 3 of 4 held-out patients in leave-one-patient-out.", ""]
base = dict(control="lowfrac", gene_set="my63", alpha=1.0, metric="frac_contrast", pair="gain_pairs_after_squares")
if "my63" in GSETS and "lowfrac" in CONTROLS:
    w = pick(setting="within", **base); s21 = w[w.patient == "SNU21"].iloc[0]
    lines.append(f"Within patient (63 genes): SNU21 gain {s21.gain_mean:+.4f} +- {s21.gain_sd:.4f} (sd over 5 folds), positive folds {s21.positive_folds}/{s21.n_folds}, paired t {s21.paired_t:.2f}, p {s21.p:.3g}.")
    for _, r in w[w.patient != "SNU21"].iterrows(): lines.append(f"   alongside {r.patient}: gain {r.gain_mean:+.4f} +- {r.gain_sd:.4f}, positive folds {r.positive_folds}/{r.n_folds}, t {r.paired_t:.2f}, p {r.p:.3g}")
    c1 = s21.positive_folds == s21.n_folds == 5; c2 = None
    if not args.quick:
        l = pick(setting="lopo", **base); l = l[l.patient != "all_heldout"]; npos = int((l.gain_mean > 0).sum()); c2 = npos >= 3
        lines.append("Leave-one-patient-out (63 genes): " + "; ".join(f"{r.patient} {r.gain_mean:+.4f}" for _, r in l.iterrows()) + f"; positive in {npos} of {len(l)}.")
    lines.append(f"Criterion 1 (all 5 folds positive on SNU21): {'met' if c1 else 'not met'}. Criterion 2 (at least 3 of 4 held-out patients positive): {'not evaluated (quick run)' if c2 is None else 'met' if c2 else 'not met'}.")
    lines.append("DECISION: the interaction term " + ("survives." if (c1 and c2) else "does not survive." if c2 is not None else "cannot be decided in a quick run."))
lines += ["", f"November set-composition SHERLOCK result, run before this decision (source results/sherlock_paired_comparisons.csv, retune_set vs retune pair labels): {nv.mean_diff:+.3f} +- {nv.sd_diff:.3f} (sd over {int(nv.n_folds)} folds, 5 folds x 3 seeds averaged per fold), SHERLOCK set higher in {int(nv.folds_sherlock_higher)} of {int(nv.n_folds)} folds."]
txt = "\n".join(lines); print(txt, flush=True); (OUT / "f_decision.txt").write_text(txt + "\n")

# ---------------- figures
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 11}); gl = {"all348": "all 348 genes", "my63": "63 myeloid-state", "non285": "285 non-myeloid"}; cols = {"SNU21": "#1b4f8a", "SNU18": "#9ab6d6", "SNU25": "#c9c9c9", "SNU33": "#7a7a7a"}
w = S[(S.control == "lowfrac") & (S.alpha == 1.0) & (S.metric == "frac_contrast") & (S.pair == "gain_pairs_after_squares") & (S.setting == "within")]
fig, ax = plt.subplots(figsize=(8, 4.8)); gsl = [g for g in GSETS if g in set(w.gene_set)]; pl = [p for p in PATIENTS if p in set(w.patient)]; bw = 0.8 / len(pl)
for j, p in enumerate(pl):
    d = w[w.patient == p].set_index("gene_set").loc[gsl]; ax.bar(np.arange(len(gsl)) + (j - (len(pl) - 1) / 2) * bw, d.gain_mean, bw, yerr=d.gain_sd, capsize=3, color=cols[p], edgecolor="k" if p == "SNU21" else "none", linewidth=1.5, label=p + (" (decision patient)" if p == "SNU21" else ""))
ax.axhline(0, color="k", lw=1); ax.set_xticks(range(len(gsl))); ax.set_xticklabels([gl[g] for g in gsl]); ax.set_xlabel("gene set"); ax.set_ylabel("gain after squares: score(c) - score(b)\n(contrast r / ceiling; mean +- sd over 5 folds)"); ax.legend(fontsize=10); ax.set_title("Pairwise-product gain after squares, within patient (lowfrac, ridge alpha 1)")
fig.tight_layout(); fig.savefig(FIG / "f_gain_within.png", dpi=150); plt.close(fig)
if not args.quick:
    l = S[(S.control == "lowfrac") & (S.alpha == 1.0) & (S.metric == "frac_contrast") & (S.pair == "gain_pairs_after_squares") & (S.setting == "lopo") & (S.patient != "all_heldout")]
    fig, ax = plt.subplots(figsize=(8, 4.8)); bw = 0.8 / len(PATIENTS)
    for j, p in enumerate(PATIENTS):
        d = l[l.patient == p].set_index("gene_set").loc[gsl]; b = ax.bar(np.arange(len(gsl)) + (j - (len(PATIENTS) - 1) / 2) * bw, d.gain_mean, bw, color=["#2a7d4f" if x > 0 else "#b03a2e" for x in d.gain_mean], edgecolor="k", linewidth=0.8)
        for k, x in enumerate(d.gain_mean): ax.text(k + (j - (len(PATIENTS) - 1) / 2) * bw, x + (0.0005 if x > 0 else -0.0005), p, ha="center", va="bottom" if x > 0 else "top", fontsize=10, rotation=90)
    ax.axhline(0, color="k", lw=1); ax.set_xticks(range(len(gsl))); ax.set_xticklabels([gl[g] for g in gsl]); ax.set_xlabel("gene set (bars labelled by held-out patient; green = gain > 0, red = gain < 0)"); ax.set_ylabel("gain after squares: score(c) - score(b)\n(contrast r / ceiling)"); ax.set_title("Leave-one-patient-out gain after squares (lowfrac, ridge alpha 1)")
    lo, hi = ax.get_ylim(); ax.set_ylim(lo - 0.15 * (hi - lo), hi + 0.15 * (hi - lo)); fig.tight_layout(); fig.savefig(FIG / "f_gain_lopo.png", dpi=150); plt.close(fig)
print(f"DONE runtime {time.time() - T0:.0f}s", flush=True)

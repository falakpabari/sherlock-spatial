"""Writes results/cortex_exploratory.md from results/cortex_exploratory/{grid,enrichment,interaction_genes_exploratory}.csv (run scripts/followup_e_summary.py first)."""
import pandas as pd, numpy as np
from pathlib import Path
HERE = Path(__file__).resolve().parent.parent; O = HERE / "results/cortex_exploratory"
G = pd.read_csv(O / "grid.csv"); E = pd.read_csv(O / "enrichment.csv"); IG = pd.read_csv(O / "interaction_genes_exploratory.csv")
L = []; A = L.append; gi = G.set_index(["control", "alpha", "gene_set", "variant"]); pm = lambda m, s: f"{m:+.4f} +/- {s:.4f}"
A("# Cortex (SEA-AD MTG, neurons): exploratory grid, adopted within-donor score\n")
A("## Status: EXPLORATORY. Nothing here is confirmatory.\n")
A("All 27 donors are exploratory. The thresholds (neighbor fraction 0.10, label floors, control definition), the scoring (contrast r over a split-half ceiling) and the within-donor score were chosen after seeing these donors, some after seeing earlier results on them. The preregistration (docs/PREREGISTRATION_CORTEX.md) was written after the first exploratory run; its stitched within-donor score leaked and its verdict is withdrawn (Outcome section). No result below is called confirmed. The cortex data have been used for design choices, so they cannot be a held-out test of the interaction term.\n")
A("## Set-up\n")
A("- Neurons (excitatory + inhibitory) focal, 27 donors, controls lowfrac / avgcomp, ridge alpha 0.1 / 1.0, designs additive / +squares / +squares+pairs, 5 block folds (seed 0), matched bound ceiling sqrt(2rho/(1+rho)). Scripts: scripts/followup_e_cortex_exploratory.py (raw rows), scripts/followup_e_summary.py, scripts/followup_e_report.py. Gene sets: results/gene_sets_reference.csv cortex rows, rule A (91 focal / 24 other / 25 neither; same as stage D) and rule B (35 / 33 / 72).")
A("- Within-donor score = ADOPTED score: per-fold predictions scored against the pooled ceiling (ceiling from the donor's held-out cells pooled over the 5 folds, 200-cell floor, 50 halves; fold r on the pooled labels with >= 30 cells in the fold, mean over folds). Predictions never cross folds. LODO = whole held-out donor, 200-cell floor, 50 halves, unchanged. The per-fold own-ceiling score (paper baseline before adoption) is shown for reference. The stitched out-of-fold score is dropped and kept only in results/pooled_probation/.")
A("- Next to every gain: shuffled-columns control (pairwise product columns row-shuffled; gain of +sq+pairs-with-shuffled-products minus +sq), the net (real minus shuffled), and the permuted-expression null gain (expression rows permuted within donor; no real signal possible). Owner rule for the null: positive null gain must not exceed +0.005 and null |r| < 0.02; negative null gains are noise overfitting.\n")
A("## Headline: all 140 genes, lowfrac, alpha 1.0\n")
A("Gain after squares = score(+sq+pairs) minus score(+sq), fraction of ceiling, mean +/- sd over 27 donors (donors positive).\n")
A("| scoring | additive | +squares | +sq+pairs | gain | shuffled-columns gain | net (gain minus shuffled) | permuted-expression null gain |\n|---|---|---|---|---|---|---|---|")
nm = {"lodo": "LODO (held-out donor)", "fold_pooled": "within donor, per fold vs pooled ceiling (ADOPTED)", "fold_own": "within donor, per fold, own ceiling (reference)"}
for v in ("lodo", "fold_pooled", "fold_own"):
    r = gi.loc[("lowfrac", 1.0, "all140", v)]; A(f"| {nm[v]} | {r.frac_a_additive:.3f} | {r.frac_b_squares:.3f} | {r.frac_c_squares_pairs:.3f} | {pm(r.gain_pairs_after_sq_mean, r.gain_pairs_after_sq_sd)} ({int(r.gain_pairs_after_sq_donors_pos)}/27) | {r.gain_shuffled_pairs_after_sq_mean:+.4f} ({int(r.gain_shuffled_pairs_after_sq_donors_pos)}/27) | {pm(r.net_gain_mean, r.net_gain_sd)} ({int(r.net_gain_donors_pos)}/27) | {r.null_gain_mean:+.4f} ({int(r.null_gain_donors_pos)}/27 > 0) |")
A("\n- LODO: a small positive gain; shuffled product columns reproduce about 29 percent of it (net about +0.010). Within donor (adopted): the gain after squares is NEGATIVE on average (about 9 of 27 donors positive); shuffled columns give about 0; the null gain is about -0.003, so the scoring does not leak. In this design, adding pairwise products does not help within donor.")
A(f"- Fractions above 1: none. In every grid cell and scoring the mean fractions are below 1; the largest per-donor fraction (mean over folds) for any model is {G[G.variant=='lodo'].max_donor_frac_any_model.max():.3f} for LODO, {G[G.variant=='fold_own'].max_donor_frac_any_model.max():.3f} for within-donor own ceiling, {G[G.variant=='fold_pooled'].max_donor_frac_any_model.max():.3f} for the adopted within-donor score. The earlier values above 1 came from the old Spearman-Brown ceiling and the stitched score.")
A(f"- Permuted-expression rule: {int(G.null_rule_pass.sum())} of {len(G)} grid cells (control x alpha x gene set x scoring) pass (max positive null gain {G.null_gain_mean.max():+.4f}; max |null r| of the three models {G.null_r_max_abs.max():.4f}). Per donor some individual donors exceed the limits (noise at one donor): see results/cortex_exploratory/per_donor.csv.\n")
A("## Interaction-gene enrichment (E6 rerun; lowfrac, alpha 1.0)\n")
A("Per-gene held-out R2 of +sq+pairs minus +sq (within: mean over folds, fold-level; LODO: held-out donor), mean over 27 donors; top 15 genes; one-sided hypergeometric test against 140 genes.\n")
A("| setting | rule | set (size) | in top 15 | expected | p enrichment |\n|---|---|---|---|---|---|")
for _, r in E.iterrows(): A(f"| {r.setting} | {r.rule} | {r.set} ({r.set_size}) | {r.in_top} | {r.expected:.1f} | {r.p_enrichment:.2f} |")
for st in ("within", "lodo"):
    c = IG[f"delta_r2_{st}_mean"]; A(f"\n- {st}: per-gene delta R2 median {c.median():+.5f}, max {c.max():+.5f}, {int((c > 0).sum())} of 140 genes above 0. The deltas are tiny (1e-3 of R2 or less). Top 5: " + ", ".join(IG.sort_values(f"delta_r2_{st}_mean", ascending=False).head(5).gene) + ".")
A("\nNo enrichment of focal or other-type markers under either rule (all p >= 0.22 for enrichment); 8 tests, none significant, no multiple-testing correction.\n")
A("## Sensitivity grid (controls x alpha x marker set)\n")
A("Gain after squares, mean +/- sd over donors (donors positive of 27); null = permuted-expression null gain; shuffled = shuffled-columns gain. Within = adopted score. Sets: all 140; rule A focal 91, other 24; rule B focal 35, other 33.\n")
A("| control | alpha | gene set | within gain | within shuffled | within null | LODO gain | LODO shuffled | LODO net | LODO null |\n|---|---|---|---|---|---|---|---|---|---|")
for c in ("lowfrac", "avgcomp"):
    for a in (0.1, 1.0):
        for g in ("all140", "A_focal", "A_other", "B_focal", "B_other"):
            w = gi.loc[(c, a, g, "fold_pooled")]; l = gi.loc[(c, a, g, "lodo")]
            A(f"| {c} | {a} | {g} | {pm(w.gain_pairs_after_sq_mean, w.gain_pairs_after_sq_sd)} ({int(w.gain_pairs_after_sq_donors_pos)}) | {w.gain_shuffled_pairs_after_sq_mean:+.4f} | {w.null_gain_mean:+.4f} | {pm(l.gain_pairs_after_sq_mean, l.gain_pairs_after_sq_sd)} ({int(l.gain_pairs_after_sq_donors_pos)}) | {l.gain_shuffled_pairs_after_sq_mean:+.4f} | {l.net_gain_mean:+.4f} ({int(l.net_gain_donors_pos)}) | {l.null_gain_mean:+.4f} |")
for v, n in (("fold_pooled", "within donor (adopted)"), ("lodo", "LODO")):
    y = G[G.variant == v]; A(f"\n- {n}: gain ranges {y.gain_pairs_after_sq_mean.min():+.4f} to {y.gain_pairs_after_sq_mean.max():+.4f} over the 20 cells; donors positive {int(y.gain_pairs_after_sq_donors_pos.min())} to {int(y.gain_pairs_after_sq_donors_pos.max())} of 27; shuffled-columns gain {y.gain_shuffled_pairs_after_sq_mean.min():+.4f} to {y.gain_shuffled_pairs_after_sq_mean.max():+.4f}; net {y.net_gain_mean.min():+.4f} to {y.net_gain_mean.max():+.4f}.")
A("\n## Earlier runs on the same donors (for comparison only)\n")
A("| run | within-donor gain after squares | LODO gain after squares |\n|---|---|---|\n| old exploratory (08, per fold, own ceiling, old formula, committed) | -0.0099 | +0.0139 |\n| step 3 first run (stitched out-of-fold, matched bound; leaks, in results/pooled_probation/) | +0.0432 | +0.0141 |")
A(f"| this run, within = per fold vs pooled ceiling (adopted) | {gi.loc[('lowfrac',1.0,'all140','fold_pooled')].gain_pairs_after_sq_mean:+.4f} | {gi.loc[('lowfrac',1.0,'all140','lodo')].gain_pairs_after_sq_mean:+.4f} |")
open(HERE / "results/cortex_exploratory.md", "w").write("\n".join(L) + "\n")

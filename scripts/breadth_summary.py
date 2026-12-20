"""Breadth suite: cross-dataset summary table, one figure and BREADTH.md for the datasets run so far (docs/PREREGISTRATION_BREADTH.md). Reads results/breadth/<dataset>/{A_summary,B_summary,interaction_enrichment}.csv.
Writes results/breadth/summary_table.csv, summary_table.md, summary_figure.png, BREADTH.md. Usage: python3 scripts/breadth_summary.py"""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from pathlib import Path
HERE = Path(__file__).resolve().parent.parent; B = HERE / "results/breadth"
DSETS = [("seaad", "SEA-AD MTG (MERFISH, 140 genes)", "SEA-AD", "donors", "#0072B2"), ("zenodo", "Zenodo 16703438 (Xenium, 366 genes)", "Zenodo", "donors", "#D55E00"), ("simvi_melanoma", "SIMVI melanoma TMA (CosMx, 960 genes), macrophage", "Melanoma", "patients", "#009E73")]
DSETS = [d for d in DSETS if (B / d[0] / "A_summary.csv").exists() and (B / d[0] / "B_summary.csv").exists()]
rows = []; ST = {}
for key, long, short, unit, col in DSETS:
    a = pd.read_csv(B / key / "A_summary.csv").iloc[0]; b = pd.read_csv(B / key / "B_summary.csv").set_index("scope"); e = pd.read_csv(B / key / "interaction_enrichment.csv") if (B / key / "interaction_enrichment.csv").exists() else None; ST[key] = (a, b, e)
    r = dict(dataset=short, units=int(a.n_units), within=a.within, across_loso=a.loso, loss_points=a.loss_points, context_recovery=a.context_recovery, placebo_mean=a.get("placebo_mean", np.nan), placebo_p=a.get("p", np.nan))
    for c in ("sparse_10pct", "sparse_3pct", "sparse_1pct"): r[c] = a.get(c, np.nan)
    mel = key == "simvi_melanoma"
    r.update(loso_scoring="all cells (primary)" if mel else "5 held tiles", across_loso_tiles=a.get("loso_tiles", np.nan), across_loso_paired=a.get("loso_paired", np.nan), across_loso_tiles_paired=a.get("loso_tiles_paired", np.nan), loss_points_tiles=a.get("loss_points_tiles", np.nan), context_recovery_tiles=a.get("context_recovery_tiles", np.nan), units_within=int(a.get("n_units_within", a.n_units)), units_loss=int(a.get("n_units_loss", a.n_units)), units_B_within=int(b.loc["within"].n_units), units_B_LOSO=int(b.loc["LOSO"].n_units))
    for sc in ("within", "LOSO"):
        x = b.loc[sc]
        if x.n_units == 0: continue
        r.update({f"additive_fraction_{sc}": x.additive_fraction_of_c, f"frac_a_{sc}": x.frac_a, f"frac_b_{sc}": x.frac_b, f"frac_c_{sc}": x.frac_c, f"gain_after_squares_{sc}": x.gain_after_squares, f"shuffled_null_gain_{sc}": x.shuffled_gain, f"permuted_null_gain_{sc}": x.permuted_null_gain, f"net_{sc}": x.net, f"units_gain_positive_{sc}": int(x.units_gain_positive), f"pass_shuffled_{sc}": bool(x.pass_shuffled_null), f"pass_permuted_{sc}": bool(x.pass_permuted_null)})
    r.update(claim1=a.claim1, claim2=a.claim2, claim3=b.loc["within"].verdict, claim4=b.loc["LOSO"].verdict); rows.append(r)
T = pd.DataFrame(rows); T = T.astype({c: "Int64" for c in T.columns if c.startswith("units_gain_positive")}); open(B / "summary_table.csv", "w").write(T.to_csv(index=False) + "Huntington (pending: file not downloadable yet)" + "," * (len(T.columns) - 1) + "\n")
f = lambda v, d=3: "n/a" if pd.isna(v) else f"{v:.{d}f}"; s4 = lambda v: "n/a" if pd.isna(v) else f"{v:+.4f}"
al = lambda r, v, t, d=3: f(v, d) if r.dataset != "Melanoma" else f"{f(v, d)} [tiles {f(t, d)}]"
hdr = "| dataset | units | within | placebo (p) | across (LOSO) | loss (points) | context recovery | additive fraction w / L | gain after squares w / L | shuffled null w / L | permuted null w / L |\n|---|---|---|---|---|---|---|---|---|---|---|\n"
md = hdr + "\n".join(f"| {r.dataset} | {r.units}{(' (within ' + str(r.units_within) + ', B 0)') if r.dataset == 'Melanoma' else ''} | {f(r.within)} | {f(r.placebo_mean)} ({f(r.placebo_p, 3)}) | {al(r, r.across_loso, r.across_loso_tiles)}{('; paired ' + f(r.across_loso_paired)) if r.dataset == 'Melanoma' else ''} | {al(r, r.loss_points, r.loss_points_tiles, 1)} | {al(r, r.context_recovery, r.context_recovery_tiles, 2)} | {f(r.additive_fraction_within)} / {f(r.additive_fraction_LOSO)} | {s4(r.gain_after_squares_within)} / {s4(r.gain_after_squares_LOSO)} | {s4(r.shuffled_null_gain_within)} / {s4(r.shuffled_null_gain_LOSO)} | {s4(r.permuted_null_gain_within)} / {s4(r.permuted_null_gain_LOSO)} |" for r in T.itertuples()) + "\n| Huntington (pending) |" + " |" * 10 + "\n"
(B / "summary_table.md").write_text("Fractions of ceiling: direction A = R2 over the Spearman-Brown reliability (4480 pipeline, DM head); direction B = contrast r over its square root (4762 suite, ridge alpha 1.0, lowfrac), additive fraction = score(a) / score(c); w = within-sample, L = leave-one-sample-out. Unit = donor (melanoma: patient). LOSO scoring: SEA-AD and Zenodo are scored on the 5 held block tiles of the held-out unit; melanoma on all focal cells of the held-out unit (the preregistration text, primary) with the 5-tile value in brackets (DEVIATIONS.md). Melanoma direction B has no unit with a valid score (no neighbour label reaches the preregistered cell floor), so its columns are n/a. Huntington is pending. Zenodo's confirmatory PASS (docs/PREREGISTRATION_CONFIRMATORY.md) is a record under its own rule (no permuted-expression null); the breadth rule scores both nulls.\n\n" + md + "\nSparse survey (direction A, fraction of ceiling, LOSO + rings from labelled cells only): " + "; ".join(f"{r.dataset} 10% {f(r.sparse_10pct)}, 3% {f(r.sparse_3pct)}, 1% {f(r.sparse_1pct)}" for r in T.itertuples()) + "\n")
# ---------------- figure
fig, ax = plt.subplots(1, 4, figsize=(12.5, 3.1), gridspec_kw=dict(width_ratios=[1.1, 0.8, 0.8, 1.5])); x0 = np.arange(len(T)); cols = {d[2]: d[4] for d in DSETS}
for i, r in enumerate(T.itertuples()):
    c = cols[r.dataset]; ax[0].bar(i - 0.2, r.within, 0.38, color=c); ax[0].bar(i + 0.2, r.across_loso, 0.38, color=c, alpha=0.45); ax[0].plot([i - 0.4, i], [r.placebo_mean] * 2, "k--", lw=1)
    ax[1].bar(i, r.loss_points, 0.6, color=c); ax[2].bar(i, r.context_recovery, 0.6, color=c)
    for j, (g, s_, p) in enumerate(((r.gain_after_squares_within, r.shuffled_null_gain_within, r.permuted_null_gain_within), (r.gain_after_squares_LOSO, r.shuffled_null_gain_LOSO, r.permuted_null_gain_LOSO))):
        xx = i * 2.4 + j; ax[3].bar(xx - 0.27, g, 0.25, color=c); ax[3].bar(xx, s_, 0.25, color="0.55"); ax[3].bar(xx + 0.27, p, 0.25, color="white", edgecolor="0.3")
for k in (0, 1, 2): ax[k].set_xticks(x0); ax[k].set_xticklabels(T.dataset)
ax[0].set_title("A: fraction of ceiling\nwithin, LOSO (light), placebo (dashed)", fontsize=8); ax[1].axhline(10, color="k", ls=":", lw=1); ax[1].set_title("A: loss, points of ceiling\n(dotted: rule, 10)", fontsize=8)
ax[2].axhline(1, color="k", ls=":", lw=1); ax[2].set_title("A: context recovery\n(oracle - LOSO) / (within - LOSO)", fontsize=8)
ax[3].set_xticks([i * 2.4 + j for i in range(len(T)) for j in (0, 1)]); ax[3].set_xticklabels([f"{r.dataset}\n{s_}" for r in T.itertuples() for s_ in ("within", "LOSO")], fontsize=7); ax[3].axhline(0, color="k", lw=0.6); ax[3].set_title("B: gain after squares (rule: 0.03, off scale)\nreal (colour), shuffled (grey), permuted (open)", fontsize=8)
for a_ in ax: a_.spines[["top", "right"]].set_visible(False); a_.tick_params(labelsize=7)
for i, r in enumerate(T.itertuples()):
    if pd.isna(r.context_recovery): ax[2].text(i, 0.15, "n/a", ha="center", fontsize=7)
    if r.units_B_within == 0: ax[3].text(i * 2.4 + 0.5, 0.001, "no valid unit", ha="center", fontsize=7)
fig.tight_layout(); fig.savefig(B / "summary_figure.png", dpi=120); plt.close(fig)
# ---------------- BREADTH.md
L = ["# Breadth suite: results for the datasets run so far (SEA-AD MTG, Zenodo 16703438, SIMVI melanoma)\n", "Preregistration: docs/PREREGISTRATION_BREADTH.md (commit 93b2748 when the runs started; later commits ccfe697 and 351ebab amend NSCLC, melanoma and Huntington only and change no cortex rule). Gene-set files: results/gene_sets_reference.csv (last commit 39727c0, sha256 cf7f7b24...), results/gene_sets_confirmatory_zenodo16703438.csv (last commit 16c2bc3, sha256 c64605a2...). Status: exploratory (see the preregistration). Per tissue, claims are never pooled. Melanoma was run later (gene-set commit bb6ff35, before any melanoma fit). NSCLC (He 2022) and Huntington (pending) are not run here.\n", "## Summary table\n", (B / "summary_table.md").read_text(), "![summary](summary_figure.png)\n"]
pct = lambda v: f"{100 * v:.1f}%"
L.append("## Claim verdicts\n")
L.append("| dataset (units) | 1 contact-scale signal | 2 district-scale loss | 3 additive | 4 no transferable interaction |\n|---|---|---|---|---|\n" + "\n".join(f"| {r.dataset} ({r.units} {'patients' if r.dataset == 'Melanoma' else 'donors'}) | {r.claim1} | {r.claim2} | {r.claim3} | {r.claim4} |" for r in T.itertuples()) + "\n| Huntington | pending | pending | pending | pending |\n")
for key, long, short, unit, col in DSETS:
    if key == "simvi_melanoma": continue
    a, b, e = ST[key]; w, lo = b.loc["within"], b.loc["LOSO"]; u = pd.read_csv(B / key / "A_per_unit.csv", index_col=0)
    L.append(f"## {long}\n")
    L.append(f"Units: {int(a.n_units)} donors ({int(a.n_sections)} sections, {int(a.focal_cells):,} focal neurons). Focal = neurons.\n")
    L.append(f"1. Contact-scale signal within a sample (A): **{a.claim1}**. Within fraction {a.within:.3f}; placebo (composition rows shuffled among the focal cells of each section, {int(a.n_shuffles)} shuffles) mean {a.placebo_mean:.3f}, sd {a.placebo_sd:.3f}, max {a.placebo_max:.3f}; {int(a.n_ge_real)} of {int(a.n_shuffles)} placebo fractions >= the real one; p = {a.p:.4f}.")
    L.append(f"2. District-scale loss across samples (A): **{a.claim2}**. LOSO {a.loso:.3f}; loss {a.loss_points:.1f} points (rule: >= 10); loss >= 10 points in {int(a.units_with_loss_ge_0p10)} of {int(a.n_units)} donors; per-donor loss median {100 * u.loss.median():.1f} points. Post hoc, not part of the rule: without the donor with the largest loss ({u.loss.idxmax()}, LOSO {u.loso[u.loss.idxmax()]:.2f}) the mean loss is {100 * u.loss.drop(u.loss.idxmax()).mean():.1f} points.")
    L.append(f"3. Additive to within a few percent (B, within-sample scoring): **{w.verdict}**. Fractions a / b / c = {w.frac_a:.4f} / {w.frac_b:.4f} / {w.frac_c:.4f}; gain after squares {w.gain_after_squares:+.4f} (positive in {int(w.units_gain_positive)} of {int(w.n_units)} donors; rule: < 0.03 or fails a null); shuffled-columns null gain {w.shuffled_gain:+.4f} (gain minus null {w.gain_after_squares - w.shuffled_gain:+.4f}; passes: {w.pass_shuffled_null}); permuted-expression null gain {w.permuted_null_gain:+.4f} (gain minus null {w.gain_minus_permuted:+.4f}; passes: {w.pass_permuted_null}); net {w.net:+.4f}. Null adoption (null gain <= +0.005 and |mean null r| < 0.02 per model): {w.null_adopted} (null gain {w.permuted_null_gain:+.4f}, max |mean null r| {w.null_mean_abs_of_mean_r_max:.4f}; reading with mean of |r| over donors: max {w.null_mean_of_abs_r_max:.4f}, adopted {w.null_adopted_literal_mean_abs_r}).")
    L.append(f"4. No transferable interaction (B, LOSO): **{lo.verdict}**. Fractions a / b / c = {lo.frac_a:.4f} / {lo.frac_b:.4f} / {lo.frac_c:.4f}; gain after squares {lo.gain_after_squares:+.4f} (positive in {int(lo.units_gain_positive)} of {int(lo.n_units)} donors); shuffled-columns null gain {lo.shuffled_gain:+.4f} (gain minus null {lo.gain_after_squares - lo.shuffled_gain:+.4f}; passes: {lo.pass_shuffled_null}); permuted-expression null gain {lo.permuted_null_gain:+.4f} (gain minus null {lo.gain_minus_permuted:+.4f}; passes: {lo.pass_permuted_null}); net {lo.net:+.4f}.\n")
    L.append(f"Reported, not entering any claim: context recovery {f(a.context_recovery, 2)} (oracle rings {a.oracle_ctx:.3f}; per-donor range {f(a.context_recovery_unit_min, 2)} to {f(a.context_recovery_unit_max, 2)} over {int(a.n_units_recovery_defined)} donors with loss >= 3 points; a value above 1 means LOSO with oracle rings scores above the within-sample expression-only model); sparse survey LOSO fraction 10% {f(a.get('sparse_10pct'))}, 3% {f(a.get('sparse_3pct'))}, 1% {f(a.get('sparse_1pct'))} (labelled-cell counts per 100 um disc in {key}/A_survey_disc_counts.csv). Additive fraction (a over c): within {w.additive_fraction_of_c:.3f}, LOSO {lo.additive_fraction_of_c:.3f}.")
    ee = e[(e.setting == "LOSO") | (e.setting == "within")]; L.append("Interaction genes (top 15 by held-out per-gene R2 gain of c over b; one-sided hypergeometric enrichment p against the base rate; descriptive): " + "; ".join(f"{r.setting} rule {r.rule} {r.set} {int(r.in_top)}/15 (expected {r.expected:.1f}) p={r.p_enrichment:.3f}" for r in ee.itertuples()) + ".\n")
L.append("## Why the Zenodo confirmatory PASS and the breadth verdict differ\n")
L.append("The confirmatory rule asked only that the LOSO gain after squares be positive in >= 6 of 8 donors with a positive net over the shuffled-columns null (7 of 8, net +0.0034: PASS); the breadth rule also requires the gain to exceed the permuted-expression null (+0.0038 against the real +0.0036) and the shuffled-columns null by more than +0.005, so the same numbers fail both nulls and claim 4 reads as holding (and the gain is below 0.03 in any case).\n")
# ---------------- melanoma
if "simvi_melanoma" in ST:
    a, b, _ = ST["simvi_melanoma"]; D = B / "simvi_melanoma"; u = pd.read_csv(D / "A_per_unit.csv", index_col=0); t = pd.read_csv(D / "tcd8/A_summary.csv").iloc[0]; dc = pd.read_csv(D / "A_survey_disc_counts.csv").set_index("rate")
    med = lambda x: "n/a" if pd.isna(x) else f"{100 * x:.1f}"
    L.append(f"""## SIMVI melanoma TMA (CosMx, 960 genes, Zenodo 14708000), focal = macrophage

Units: patients with >= 100 macrophages (11 of 25; 26 TMA cores, patient 31790 has two). Neighbour types: the 8 coarse types of the preregistration. Status: exploratory.

Gene sets (Bruker SkinCancer_6k, committed before any fit, reference_*.csv): fine macrophage 0 rule A focal markers (69 other); the preregistered lineage retry (myeloid = Macrophage + Neutrophil + pDC + Mast; Monocyte and cDC under 100 reference cells) gives 1 focal marker (LYZ; 49 other): **the retry fails**. Direction B is macrophage, all genes only; no gene-set analyses.

1. Contact-scale signal within a sample (A): **{a.claim1}**. Within fraction {a.within:.3f} over {int(a.n_units_within)} valid units; placebo ({int(a.n_shuffles)} shuffles) mean {a.placebo_mean:.3f}, sd {a.placebo_sd:.3f}, max {a.placebo_max:.3f}; {int(a.n_ge_real)} of {int(a.n_shuffles)} >= real; p = {a.p:.4f}.
2. District-scale loss across samples (A): **{a.claim2}**. Primary (LOSO scored on all focal cells of the held patient): LOSO {a.loso:.3f} over {int(a.n_units_loso)} units ({a.loso_paired:.3f} on the {int(a.n_units_loss)} units that also have a within score, within {a.within_paired:.3f}; loss and recovery use these {int(a.n_units_loss)}); loss {a.loss_points:.1f} points (rule: >= 10); >= 10 points in {int(a.units_with_loss_ge_0p10)} of {int(a.n_units_loss)}; per-patient median {med(u.loss.median())} points. 5-tile scoring (as cortex): LOSO {a.loso_tiles:.3f} ({a.loso_tiles_paired:.3f} on the paired units), loss {a.loss_points_tiles:.1f} points.
Read the two A verdicts with this: the within fraction is **negative** (the model does worse than the mean composition of the held cells), so claim 1 "holds" only in the sense of the rule (above a placebo that is more negative), and the negative loss means LOSO, with about 2,900 training cells, scores above the within-sample fits (a few hundred cells or fewer); it is not evidence that the signal transfers without loss.

3. Additive to within a few percent (B, within-sample): **{b.loc['within'].verdict}**. {int(b.loc['within'].n_units)} valid units.
4. No transferable interaction (B, LOSO): **{b.loc['LOSO'].verdict}**. {int(b.loc['LOSO'].n_units)} valid units.

Why B has no unit: no neighbour-type pair label reaches the preregistered floor (>= 200 focal cells in >= 3 patients) among 3,101 macrophages with a labelled neighbour, so no contrast r, additive fraction, gain or null exists (raw/B_labels.csv, raw/B_pair_counts.csv). Interaction genes: not applicable (no gene set passes the stop rule).

Reported, not entering any claim: context recovery {f(a.context_recovery, 2)} primary (oracle rings {a.oracle_paired:.3f} on paired units; not defined when the loss is under 3 points), {f(a.context_recovery_tiles, 2)} on tiles (loss under 10 points, so the ratio is unstable); sparse survey LOSO fraction, all cells: 10% {f(a.sparse_10pct)}, 3% {f(a.sparse_3pct)}, 1% {f(a.sparse_1pct)} (tiles: {f(a.sparse_10pct_tiles)}, {f(a.sparse_3pct_tiles)}, {f(a.sparse_1pct_tiles)}); labelled cells per 100 um disc (median of section medians) 10% {dc.labelled_per_100um_disc_median_of_section_medians[0.1]:g}, 3% {dc.labelled_per_100um_disc_median_of_section_medians[0.03]:g}, 1% {dc.labelled_per_100um_disc_median_of_section_medians[0.01]:g}.

SECONDARY, T CD8 (tcd8/, in no claim): within {t.within:.3f} ({int(t.n_units_within)} valid units), placebo {t.placebo_mean:.3f} (p {t.p:.4f}), LOSO all cells {t.loso:.3f} ({int(t.n_units_loso)} units; tiles {t.loso_tiles:.3f}), paired loss {t.loss_points:.1f} points (tiles {t.loss_points_tiles:.1f}); claim rules would read "{t.claim1}" / "{t.claim2}"; direction B 0 valid units.

Caveats: per-unit cells are few (100 to 579 macrophages), per-repeat scores on 20 percent tiles are noisy (A_per_unit.csv); units whose training folds are not larger than the committed validation draw have no within score.
""")
L.append("""## Caveats on the cortex verdicts (verdicts unchanged)
- SEA-AD claim 2: the mean loss of 10.4 points passes the 10-point rule, but the median per-donor loss is 0.1 points, and without donor H21.33.028 the mean loss is 3.6 points (post hoc).
- Zenodo claim 3: depends on how the null r criterion is read; |mean r| over donors = 0.014 (adopted reading) passes < 0.02, mean |r| = 0.0205 does not (claim 3 would then be "cannot be decided").
- Context recovery above 1 (SEA-AD 4.91, Zenodo 2.97) means LOSO with oracle context scores above the within-sample expression-only model.
""")
L.append("Files: per-dataset README.md, A_*.csv (direction A), B_*.csv (direction B), interaction_*.csv; DEVIATIONS.md and issues.md in this folder.\n")
(B / "BREADTH.md").write_text("\n".join(L)); print("\n".join(L)[:3000])

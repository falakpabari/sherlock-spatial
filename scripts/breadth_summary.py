"""Breadth suite: cross-dataset summary table, one figure and BREADTH.md for the datasets run so far (docs/PREREGISTRATION_BREADTH.md). Reads results/breadth/<dataset>/{A_summary,B_summary,interaction_enrichment}.csv.
Writes results/breadth/summary_table.csv, summary_table.md, summary_figure.png, BREADTH.md. Usage: python3 scripts/breadth_summary.py"""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from pathlib import Path
HERE = Path(__file__).resolve().parent.parent; B = HERE / "results/breadth"
DSETS = [("seaad", "SEA-AD MTG (MERFISH, 140 genes)", "SEA-AD", "donors", "#0072B2"), ("zenodo", "Zenodo 16703438 (Xenium, 366 genes)", "Zenodo", "donors", "#D55E00"), ("simvi_melanoma", "SIMVI melanoma TMA (CosMx, 960 genes), macrophage", "Melanoma", "patients", "#009E73"), ("cosmx_nsclc", "CosMx NSCLC (He 2022, 960 genes), plasmablast", "NSCLC", "patients", "#CC79A7")]
ALLC = ("Melanoma", "NSCLC")   # LOSO scored on all focal cells (primary), 5 tiles beside it
SR = pd.read_csv(B / "second_readings.csv").set_index("dataset")   # scripts/breadth_second_readings.py
DSETS = [d for d in DSETS if (B / d[0] / "A_summary.csv").exists() and (B / d[0] / "B_summary.csv").exists()]
rows = []; ST = {}
for key, long, short, unit, col in DSETS:
    a = pd.read_csv(B / key / "A_summary.csv").iloc[0]; b = pd.read_csv(B / key / "B_summary.csv").set_index("scope"); e = pd.read_csv(B / key / "interaction_enrichment.csv") if (B / key / "interaction_enrichment.csv").exists() else None; ST[key] = (a, b, e)
    r = dict(dataset=short, units=int(a.n_units), within=a.within, across_loso=a.loso, loss_points=a.loss_points, context_recovery=a.context_recovery, placebo_mean=a.get("placebo_mean", np.nan), placebo_p=a.get("p", np.nan))
    for c in ("sparse_10pct", "sparse_3pct", "sparse_1pct"): r[c] = a.get(c, np.nan)
    mel = short in ALLC
    r.update(loso_scoring="all cells (primary)" if mel else "5 held tiles", across_loso_tiles=a.get("loso_tiles", np.nan), across_loso_paired=a.get("loso_paired", np.nan), across_loso_tiles_paired=a.get("loso_tiles_paired", np.nan), loss_points_tiles=a.get("loss_points_tiles", np.nan), context_recovery_tiles=a.get("context_recovery_tiles", np.nan), units_within=int(a.get("n_units_within", a.n_units)), units_loss=int(a.get("n_units_loss", a.n_units)), units_B_within=int(b.loc["within"].n_units), units_B_LOSO=int(b.loc["LOSO"].n_units))
    for sc in ("within", "LOSO"):
        x = b.loc[sc]
        if x.n_units == 0: continue
        r.update({f"additive_fraction_{sc}": x.additive_fraction_of_c, f"frac_a_{sc}": x.frac_a, f"frac_b_{sc}": x.frac_b, f"frac_c_{sc}": x.frac_c, f"gain_after_squares_{sc}": x.gain_after_squares, f"shuffled_null_gain_{sc}": x.shuffled_gain, f"permuted_null_gain_{sc}": x.permuted_null_gain, f"net_{sc}": x.net, f"units_gain_positive_{sc}": int(x.units_gain_positive), f"pass_shuffled_{sc}": bool(x.pass_shuffled_null), f"pass_permuted_{sc}": bool(x.pass_permuted_null)})
    x = SR.loc[key]; r.update(claim1=a.claim1, claim2=a.claim2, claim3=b.loc["within"].verdict, claim4=b.loc["LOSO"].verdict, claim1_second_within_above_0=x.claim1_second_within_above_0, units_positive_ceiling_and_500_focal=int(x.units_positive_ceiling_and_500_focal), units_total=int(x.units_total), direction_A_validity_second=x.direction_A_validity); rows.append(r)
T = pd.DataFrame(rows); T = T.astype({c: "Int64" for c in T.columns if c.startswith("units_gain_positive")}); open(B / "summary_table.csv", "w").write(T.to_csv(index=False) + "Huntington (pending: file not downloadable yet)" + "," * (len(T.columns) - 1) + "\n")
f = lambda v, d=3: "n/a" if pd.isna(v) else f"{v:.{d}f}"; s4 = lambda v: "n/a" if pd.isna(v) else f"{v:+.4f}"
al = lambda r, v, t, d=3: f(v, d) if r.dataset not in ALLC else f"{f(v, d)} [tiles {f(t, d)}]"
hdr = "| dataset | units | within | placebo (p) | across (LOSO) | loss (points) | context recovery | additive fraction w / L | gain after squares w / L | shuffled null w / L | permuted null w / L | units with ceiling > 0 and >= 500 focal cells (second reading) | claim 1 registered / second (within also > 0) |\n|---|---|---|---|---|---|---|---|---|---|---|---|---|\n"
md = hdr + "\n".join(f"| {r.dataset} | {r.units}{(' (within ' + str(r.units_within) + ', B ' + str(r.units_B_within) + ')') if r.dataset in ALLC else ''} | {f(r.within)} | {f(r.placebo_mean)} ({f(r.placebo_p, 3)}) | {al(r, r.across_loso, r.across_loso_tiles)}{('; paired ' + f(r.across_loso_paired)) if r.dataset in ALLC else ''} | {al(r, r.loss_points, r.loss_points_tiles, 1)} | {al(r, r.context_recovery, r.context_recovery_tiles, 2)} | {f(r.additive_fraction_within)} / {f(r.additive_fraction_LOSO)} | {s4(r.gain_after_squares_within)} / {s4(r.gain_after_squares_LOSO)} | {s4(r.shuffled_null_gain_within)} / {s4(r.shuffled_null_gain_LOSO)} | {s4(r.permuted_null_gain_within)} / {s4(r.permuted_null_gain_LOSO)} | {r.units_positive_ceiling_and_500_focal} of {r.units_total}{': INSUFFICIENT' if r.direction_A_validity_second == 'insufficient' else ''} | {r.claim1.split(' (')[0]} / {r.claim1_second_within_above_0.split(' (')[0]} |" for r in T.itertuples()) + "\n| Huntington (pending) |" + " |" * 12 + "\n"
(B / "summary_table.md").write_text("Fractions of ceiling: direction A = R2 over the Spearman-Brown reliability (4480 pipeline, DM head); direction B = contrast r over its square root (4762 suite, ridge alpha 1.0, lowfrac), additive fraction = score(a) / score(c); w = within-sample, L = leave-one-sample-out. Unit = donor (melanoma, NSCLC: patient). LOSO scoring: SEA-AD and Zenodo are scored on the 5 held block tiles of the held-out unit; melanoma and NSCLC on all focal cells of the held-out unit (the preregistration text, primary) with the 5-tile value in brackets (DEVIATIONS.md). Melanoma direction B has no unit with a valid score (no neighbour label reaches the preregistered cell floor), so its columns are n/a; NSCLC direction B has fewer than 5 units with a score, so its direction B numbers enter no claim. The last two columns hold the second readings, added after the cortex and melanoma results were seen (preregistration amendment, third entry); INSUFFICIENT = fewer than 5 units with both a positive ceiling and at least 500 focal cells (direction A), registered numbers kept. Huntington is pending. Zenodo's confirmatory PASS (docs/PREREGISTRATION_CONFIRMATORY.md) is a record under its own rule (no permuted-expression null); the breadth rule scores both nulls.\n\n" + md + "\nSparse survey (direction A, fraction of ceiling, LOSO + rings from labelled cells only): " + "; ".join(f"{r.dataset} 10% {f(r.sparse_10pct)}, 3% {f(r.sparse_3pct)}, 1% {f(r.sparse_1pct)}" for r in T.itertuples()) + "\n")
# ---------------- figure
fig, ax = plt.subplots(1, 4, figsize=(14.5, 3.3), gridspec_kw=dict(width_ratios=[1.1, 0.8, 0.8, 2.0])); x0 = np.arange(len(T)); cols = {d[2]: d[4] for d in DSETS}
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
    elif r.units_B_within < 5: ax[3].text(i * 2.4 + 0.5, -0.0045, f"{r.units_B_within} units,\nno claim", ha="center", fontsize=6)
fig.tight_layout(); fig.savefig(B / "summary_figure.png", dpi=120); plt.close(fig)
# ---------------- BREADTH.md
L = ["# Breadth suite: results for the datasets run so far (SEA-AD MTG, Zenodo 16703438, SIMVI melanoma, CosMx NSCLC)\n", "Preregistration: docs/PREREGISTRATION_BREADTH.md (commit 93b2748 when the runs started; later commits ccfe697 and 351ebab amend NSCLC, melanoma and Huntington only and change no cortex rule). Gene-set files: results/gene_sets_reference.csv (last commit 39727c0, sha256 cf7f7b24...), results/gene_sets_confirmatory_zenodo16703438.csv (last commit 16c2bc3, sha256 c64605a2...). Status: exploratory (see the preregistration). Per tissue, claims are never pooled. Melanoma was run later (gene-set commit bb6ff35, before any melanoma fit). NSCLC (He 2022) was run last, on the VM (focal type and gene sets committed before any NSCLC fit). Huntington (pending) is not run here.\n", "## Summary table\n", (B / "summary_table.md").read_text(), "![summary](summary_figure.png)\n"]
pct = lambda v: f"{100 * v:.1f}%"
L.append("## Claim verdicts\n")
L.append("Claims 1 to 4 are the registered readings. 'Claim 1, second' and the sample count are SECOND READINGS added after the cortex and melanoma results were seen (preregistration amendment, third entry; no NSCLC score had been read). A dataset that is insufficient under the second reading has its registered verdicts in the appendix.\n")
VH = "| dataset (units) | units with ceiling > 0 and >= 500 focal cells | 1 contact-scale signal | claim 1, second (within also > 0) | 2 district-scale loss | 3 additive | 4 no transferable interaction |\n|---|---|---|---|---|---|---|\n"
def vrow(r, full): 
    head = f"| {r.dataset} ({r.units} {'patients' if r.dataset in ALLC else 'donors'}) | {r.units_positive_ceiling_and_500_focal} of {r.units_total} |"
    if not full and r.direction_A_validity_second == "insufficient": return head + f" insufficient (direction A; appendix) | insufficient | insufficient (appendix) | {r.claim3} | {r.claim4} |"
    return head + f" {r.claim1} | {r.claim1_second_within_above_0} | {r.claim2} | {r.claim3} | {r.claim4} |"
L.append(VH + "\n".join(vrow(r, False) for r in T.itertuples()) + "\n| Huntington | pending | pending | pending | pending | pending | pending |\n")
UN = pd.read_csv(B / "second_readings_samples.csv", dtype={"donor": str})
L.append("Per-unit focal cells (and ceiling) behind the count, for the insufficient datasets and NSCLC (all units of every dataset: second_readings_samples.csv):\n\n" + "\n".join(f"- {r.dataset}: " + ", ".join(f"{q.donor} {int(q.focal_cells):,}" + (f" (ceiling {q.ceiling:.2f})" if q.focal_cells >= 100 else "") for q in UN[UN.dataset == k].sort_values("focal_cells", ascending=False).itertuples()) for k, r in zip([d[0] for d in DSETS], T.itertuples()) if r.direction_A_validity_second == "insufficient") + "\n")
for key, long, short, unit, col in DSETS:
    if key in ("simvi_melanoma", "cosmx_nsclc"): continue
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
# ---------------- NSCLC
if "cosmx_nsclc" in ST:
    a, b, _ = ST["cosmx_nsclc"]; D = B / "cosmx_nsclc"; u = pd.read_csv(D / "A_per_unit.csv", index_col=0); dc = pd.read_csv(D / "A_survey_disc_counts.csv").set_index("rate"); fr = pd.read_csv(B / "nsclc_focal_rule.csv").set_index("candidate"); w_, lo_ = b.loc["within"], b.loc["LOSO"]
    L.append(f"""## CosMx NSCLC (He 2022; 8 slides, 5 patients, 960 genes), focal = plasmablast

Units: 5 patients (all slides of a patient held out together; section = slide), {int(a.focal_cells):,} focal plasmablasts. Neighbour types: the 9 coarse types of the niche-project NSCLC loader. Coordinates: pixels x 0.18 um (He et al. methods, 180 nm/pixel). Status: exploratory.

Focal type, by the preregistered rule (../breadth/nsclc_focal_rule.csv): Plasmablast and Endothelial have 1 rule A focal marker each, every other candidate 0; the tie goes to more focal cells ({int(fr.focal_cells['Plasmablast']):,} against {int(fr.focal_cells['Endothelial']):,}). 804 of the 960 panel genes are in the reference. Gene sets (Bruker LungCancer_6k, committed before any fit, cosmx_nsclc/reference_*.csv): fine type {int(fr.ruleA_focal['Plasmablast'])} rule A focal marker ({int(fr.ruleA_other['Plasmablast'])} other); the preregistered lineage retry (lymphoid) gives 2 focal markers (19 other): **the retry fails**. Direction B is plasmablast, all genes only; no gene-set or interaction-gene enrichment analysis. The marker rule barely separates the focal type from the rest on this panel, so the focal choice rests on one gene.

1. Contact-scale signal within a sample (A): **{a.claim1}**. Within fraction {a.within:.3f} ({int(a.n_units_within)} units); placebo ({int(a.n_shuffles)} shuffles) mean {a.placebo_mean:.3f}, sd {a.placebo_sd:.3f}, max {a.placebo_max:.3f}; {int(a.n_ge_real)} of {int(a.n_shuffles)} >= real; p = {a.p:.4f}. Second reading (within also > 0): **does not hold**.
Plainly: the within-sample fraction is **negative**, so claim 1 "holds" only because the placebo is worse; it is not evidence of signal. Per patient the within fraction is positive in {int((u.within > 0).sum())} of 5 ({", ".join(f"{i} {v:+.3f}" for i, v in u.within.items())}).
2. District-scale loss across samples (A): **{a.claim2}**. LOSO {a.loso:.3f} (all focal cells of the held patient); loss {a.loss_points:.1f} points (rule: >= 10); >= 10 points in {int(a.units_with_loss_ge_0p10)} of {int(a.n_units_loss)}; per-patient median {100 * u.loss.median():.1f} points. 5-tile scoring: LOSO {a.loso_tiles:.3f}, loss {a.loss_points_tiles:.1f} points. Plainly: there is no positive within-sample score to lose, so the verdict says that prediction is much worse on a new patient (below the held-cell mean in both settings), not that a real signal is lost.
3. Additive to within a few percent (B, within-sample): **{w_.verdict}**. {int(w_.n_units)} units with a score (Lung5, Lung9). Shown for the record only: fractions a / b / c = {w_.frac_a:.3f} / {w_.frac_b:.3f} / {w_.frac_c:.3f}; gain after squares {w_.gain_after_squares:+.4f}; shuffled-columns null {w_.shuffled_gain:+.4f}; permuted-expression null {w_.permuted_null_gain:+.4f}.
4. No transferable interaction (B, LOSO): **{lo_.verdict}**. {int(lo_.n_units)} units. For the record: a / b / c = {lo_.frac_a:.3f} / {lo_.frac_b:.3f} / {lo_.frac_c:.3f}; gain {lo_.gain_after_squares:+.4f}; shuffled null {lo_.shuffled_gain:+.4f}; permuted null {lo_.permuted_null_gain:+.4f}.

Why B has 2 units: three neighbour labels are supported (T/NK+fibroblast, T/NK+myeloid, fibroblast+myeloid); a patient needs all three with >= 200 focal cells, which only Lung5 and Lung9 have (cosmx_nsclc/raw/B_labels.csv).

Reported, not entering any claim: context recovery {a.context_recovery:.2f} (oracle rings {a.oracle_ctx:.3f}; per-patient {a.context_recovery_unit_min:.2f} to {a.context_recovery_unit_max:.2f}); sparse survey LOSO fraction, all cells: 10% {a.sparse_10pct:.3f}, 3% {a.sparse_3pct:.3f}, 1% {a.sparse_1pct:.3f} (tiles: {a.sparse_10pct_tiles:.3f}, {a.sparse_3pct_tiles:.3f}, {a.sparse_1pct_tiles:.3f}); labelled cells per 100 um disc (median of section medians) 10% {dc.labelled_per_100um_disc_median_of_section_medians[0.1]:g}, 3% {dc.labelled_per_100um_disc_median_of_section_medians[0.03]:g}, 1% {dc.labelled_per_100um_disc_median_of_section_medians[0.01]:g}.
""")
# ---------------- melanoma
MEL_AT = len(L)
if "simvi_melanoma" in ST:
    a, b, _ = ST["simvi_melanoma"]; D = B / "simvi_melanoma"; u = pd.read_csv(D / "A_per_unit.csv", index_col=0); t = pd.read_csv(D / "tcd8/A_summary.csv").iloc[0]; dc = pd.read_csv(D / "A_survey_disc_counts.csv").set_index("rate")
    med = lambda x: "n/a" if pd.isna(x) else f"{100 * x:.1f}"
    L.append(f"""## SIMVI melanoma TMA (CosMx, 960 genes, Zenodo 14708000), focal = macrophage

Units: patients with >= 100 macrophages (11 of 25; 26 TMA cores, patient 31790 has two). Neighbour types: the 8 coarse types of the preregistration. Status: exploratory.

Gene sets (Bruker SkinCancer_6k, committed before any fit, reference_*.csv): fine macrophage 0 rule A focal markers (69 other); the preregistered lineage retry (myeloid = Macrophage + Neutrophil + pDC + Mast; Monocyte and cDC under 100 reference cells) gives 1 focal marker (LYZ; 49 other): **the retry fails**. Direction B is macrophage, all genes only; no gene-set analyses.

1. Contact-scale signal within a sample (A): **{a.claim1}**. Within fraction {a.within:.3f} over {int(a.n_units_within)} valid units; placebo ({int(a.n_shuffles)} shuffles) mean {a.placebo_mean:.3f}, sd {a.placebo_sd:.3f}, max {a.placebo_max:.3f}; {int(a.n_ge_real)} of {int(a.n_shuffles)} >= real; p = {a.p:.4f}.
2. District-scale loss across samples (A): **{a.claim2}**. Primary (LOSO scored on all focal cells of the held patient): LOSO {a.loso:.3f} over {int(a.n_units_loso)} units ({a.loso_paired:.3f} on the {int(a.n_units_loss)} units that also have a within score, within {a.within_paired:.3f}; loss and recovery use these {int(a.n_units_loss)}); loss {a.loss_points:.1f} points (rule: >= 10); >= 10 points in {int(a.units_with_loss_ge_0p10)} of {int(a.n_units_loss)}; per-patient median {med(u.loss.median())} points. 5-tile scoring (as cortex): LOSO {a.loso_tiles:.3f} ({a.loso_tiles_paired:.3f} on the paired units), loss {a.loss_points_tiles:.1f} points.
Read the two A verdicts with this: the within fraction is **negative** (the model does worse than the mean composition of the held cells), so claim 1 "holds" only in the sense of the rule (above a placebo that is more negative), and the negative loss means LOSO, with about 2,900 training cells, scores above the within-sample fits (a few hundred cells or fewer); it is not evidence that the signal transfers without loss.
Plainly: the within-sample fraction is negative, so claim 1 "holds" only because the placebo is worse; it is not evidence of signal.

3. Additive to within a few percent (B, within-sample): **{b.loc['within'].verdict}**. {int(b.loc['within'].n_units)} valid units.
4. No transferable interaction (B, LOSO): **{b.loc['LOSO'].verdict}**. {int(b.loc['LOSO'].n_units)} valid units.

Why B has no unit: no neighbour-type pair label reaches the preregistered floor (>= 200 focal cells in >= 3 patients) among 3,101 macrophages with a labelled neighbour, so no contrast r, additive fraction, gain or null exists (raw/B_labels.csv, raw/B_pair_counts.csv). Interaction genes: not applicable (no gene set passes the stop rule).

Reported, not entering any claim: context recovery {f(a.context_recovery, 2)} primary (oracle rings {a.oracle_paired:.3f} on paired units; not defined when the loss is under 3 points), {f(a.context_recovery_tiles, 2)} on tiles (loss under 10 points, so the ratio is unstable); sparse survey LOSO fraction, all cells: 10% {f(a.sparse_10pct)}, 3% {f(a.sparse_3pct)}, 1% {f(a.sparse_1pct)} (tiles: {f(a.sparse_10pct_tiles)}, {f(a.sparse_3pct_tiles)}, {f(a.sparse_1pct_tiles)}); labelled cells per 100 um disc (median of section medians) 10% {dc.labelled_per_100um_disc_median_of_section_medians[0.1]:g}, 3% {dc.labelled_per_100um_disc_median_of_section_medians[0.03]:g}, 1% {dc.labelled_per_100um_disc_median_of_section_medians[0.01]:g}.

SECONDARY, T CD8 (tcd8/, in no claim): within {t.within:.3f} ({int(t.n_units_within)} valid units), placebo {t.placebo_mean:.3f} (p {t.p:.4f}), LOSO all cells {t.loso:.3f} ({int(t.n_units_loso)} units; tiles {t.loso_tiles:.3f}), paired loss {t.loss_points:.1f} points (tiles {t.loss_points_tiles:.1f}); claim rules would read "{t.claim1}" / "{t.claim2}"; direction B 0 valid units.

Caveats: per-unit cells are few (100 to 579 macrophages), per-repeat scores on 20 percent tiles are noisy (A_per_unit.csv); units whose training folds are not larger than the committed validation draw have no within score.
""")
APP = [r for r in T.itertuples() if r.direction_A_validity_second == "insufficient"]
if APP:
    moved = L[MEL_AT:] if any(r.dataset == "Melanoma" for r in APP) else []; del L[MEL_AT:MEL_AT + len(moved)]
L.append("""## Caveats on the cortex verdicts (verdicts unchanged)
- SEA-AD claim 2: the mean loss of 10.4 points passes the 10-point rule, but the median per-donor loss is 0.1 points, and without donor H21.33.028 the mean loss is 3.6 points (post hoc).
- Zenodo claim 3: depends on how the null r criterion is read; |mean r| over donors = 0.014 (adopted reading) passes < 0.02, mean |r| = 0.0205 does not (claim 3 would then be "cannot be decided").
- Context recovery above 1 (SEA-AD 4.91, Zenodo 2.97) means LOSO with oracle context scores above the within-sample expression-only model.
""")
if APP:
    L.append("## Appendix: registered verdicts of the datasets that are insufficient under the second reading\n")
    L.append("These are the preregistered readings, unchanged.\n\n" + VH + "\n".join(vrow(r, True) for r in APP) + "\n")
    L += moved
L.append("Files: per-dataset README.md, A_*.csv (direction A), B_*.csv (direction B), interaction_*.csv; DEVIATIONS.md and issues.md in this folder.\n")
(B / "BREADTH.md").write_text("\n".join(L)); print("\n".join(L)[:3000])

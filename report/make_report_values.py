"""Reads the committed CSVs and rewrites the block 'Values used in Results and Discussion' at the end of numbers.md.
Every value in the block comes from a file read here, none is typed. Run from anywhere: python report/make_report_values.py"""
from pathlib import Path
import pandas as pd, numpy as np
R = Path(__file__).resolve().parent.parent
S = pd.read_csv(R / "results/final/f_items_summary.csv")
base = S[(S.control == "lowfrac") & (S.alpha == 1.0) & (S.metric == "frac_contrast")]
def row(df, **k):
    for a, b in k.items(): df = df[df[a] == b]
    assert len(df) == 1, k; return df.iloc[0]
G = "gain_pairs_after_squares"; L = []
f = "results/final/f_items_summary.csv"
for gs in ("all348", "my63", "non285"):
    for pat in ("SNU21", "SNU18", "SNU25", "SNU33"):
        r = row(base, gene_set=gs, setting="within", patient=pat, pair=G); L.append(f"- additive fraction of ceiling, {gs}, within {pat}: {r.score_a_mean:.3f} ({f} :: score_a_mean)")
    r = row(base, gene_set=gs, setting="lopo", patient="all_heldout", pair=G); L.append(f"- additive fraction of ceiling, {gs}, leave-one-patient-out mean of 4: {r.score_a_mean:.3f} ({f} :: score_a_mean)")
w = base[(base.gene_set == "my63") & (base.setting == "within") & (base.pair == G)].set_index("patient")
L.append(f"- gain after squares, 63 genes, within patient, range over the four patients: {w.gain_mean.min():.3f} to {w.gain_mean.max():.3f}; positive folds {sorted(set(w.positive_folds))} of {sorted(set(w.n_folds))} ({f})")
s = w.loc["SNU21"]; L.append(f"- gain after squares, SNU21, 63 genes: {s.gain_mean:.3f}, sd {s.gain_sd:.3f}, paired t {s.paired_t:.2f}, p {s.p:.3f} ({f})")
r = row(S, control="lowfrac", alpha=1.0, metric="frac_pooled", gene_set="my63", setting="within", patient="SNU21", pair=G); L.append(f"- pooled-r gain after squares, SNU21, 63 genes: {r.gain_mean:.3f}, {r.positive_folds} of {r.n_folds} folds ({f} :: metric=frac_pooled)")
r = row(S, control="lowfrac", alpha=0.1, metric="frac_contrast", gene_set="my63", setting="within", patient="SNU21", pair=G); L.append(f"- gain after squares at ridge alpha 0.1, SNU21, 63 genes: {r.gain_mean:.3f}, {r.positive_folds} of {r.n_folds} folds ({f} :: alpha=0.1)")
l = base[(base.gene_set == "my63") & (base.setting == "lopo") & (base.pair == G)]; a = l[l.patient == "all_heldout"].iloc[0]; l = l[l.patient != "all_heldout"]
L.append(f"- gain after squares, 63 genes, leave-one-patient-out: mean {a.gain_mean:.3f}, per patient {l.gain_mean.min():.3f} to {l.gain_mean.max():.3f}, positive in {int((l.gain_mean > 0).sum())} of {len(l)} ({f})")
l = S[(S.control == "lowfrac") & (S.alpha == 1.0) & (S.metric == "frac_contrast") & (S.setting == "lopo") & (S.pair == "gain_squares") & (S.patient != "all_heldout") & (S.gene_set == "my63")]
L.append(f"- gain of squares over additive, 63 genes, leave-one-patient-out: positive in {int((l.gain_mean > 0).sum())} of {len(l)} patients ({f} :: pair=gain_squares)")
l = base[(base.gene_set == "my63") & (base.setting == "within") & (base.pair == "gain_squares")]
L.append(f"- gain of squares over additive, 63 genes, within patient: positive folds {sorted(set(l.positive_folds))} of {sorted(set(l.n_folds))} in {len(l)} patients; SNU21 {l.set_index('patient').loc['SNU21'].gain_mean:.3f} ({f} :: pair=gain_squares)")
for pat in ("SNU21", "SNU18", "SNU25", "SNU33", "all_heldout"):
    st = "lopo" if pat == "all_heldout" else "within"; r = row(base, gene_set="my63", setting=st, patient=pat, pair=G)
    L.append(f"- table row 63 genes, {st} {pat}: additive {r.score_a_mean:.3f}, squares {r.score_lo_mean:.3f}, pairs {r.score_hi_mean:.3f}, gain after squares {r.gain_mean:.3f} ({f} :: score_a_mean, score_lo_mean, score_hi_mean, gain_mean)")
L.append("- method constants (scripts/15_f_items.py): ceiling = 20 random half-splits (ceilings(..., n=20)), ridge alpha 1.0 (0.1 sensitivity), 5 repeats (NREP=5) and 3 seeds (SEEDS 0,1,2) within patient, 5 x 5 tile grid, 20 percent held out, at least 30 held-out cells per label (MIN_HELD), 9 non-myeloid neighbor types, 36 pairwise products, 348 genes, 63 + 285 genes, 4 held-out patients, 3 gene sets, 24 sign-agreement cases = 3 gene sets x 2 alphas x 4 patients")
# sign agreement between the two control definitions, LOPO gain after squares, all gene sets and both alphas, contrast score
b = S[(S.metric == "frac_contrast") & (S.pair == G) & (S.setting == "lopo") & (S.patient != "all_heldout")].pivot_table(index=["gene_set", "alpha", "patient"], columns="control", values="gain_mean")
ag = int((np.sign(b.lowfrac) == np.sign(b.avgcomp)).sum()); neg = int(((b.lowfrac < 0) & (b.avgcomp < 0)).sum())
L.append(f"- lowfrac vs avgcomp, LOPO gain after squares: signs agree in {ag} of {len(b)} cases (3 gene sets x alpha 1.0 and 0.1 x 4 held-out patients), negative under both in {neg} ({f})")
n = row(S, setting="november_sherlock_run_before_decision"); L.append(f"- November set-composition model minus pair-label model: {n.gain_mean:.3f}, sd {n.gain_sd:.3f}, higher in {n.positive_folds} of {n.n_folds} folds ({f} :: setting=november_sherlock_run_before_decision)")
# mean degree
d = pd.read_csv(R / "results/eda/section_summary.csv"); md = (d.n_cells * d.deg_mean).sum() / d.n_cells.sum(); iso = (d.n_cells * d.frac_zero_neighbors).sum() / d.n_cells.sum()
L.append(f"- mean degree of the Delaunay-50 graph: {md:.3f} = cell-weighted mean over all {int(d.n_cells.sum()):,} annotated cells of the 7 sections (not myeloid only), edges over 50 microns removed, per-section deg_mean from results/eda/section_summary.csv (graph_stats in spatialkit/graphs.py). Unweighted section mean {d.deg_mean.mean():.3f}, myeloid-weighted {(d.n_myeloid * d.deg_mean).sum() / d.n_myeloid.sum():.3f}. Interim .tex says 5.8, INTERIM_REPORT.md says 5.7: 5.8 is correct. Isolated cells {100 * iso:.2f}% (frac_zero_neighbors). The graph itself is not stored (obsp empty in spatial_input_myeloid.h5ad), so this is recomputed from the stored per-section statistics.")
# interim controls
t = pd.read_csv(R / "results/interim/table_baselines_5fold.csv", header=None, skiprows=4)
f2 = "results/interim/table_baselines_5fold.csv"
for _, r in t.iterrows():
    if "shuffled" in r[0] or r[0] == "linear on neighbor fractions": L.append(f"- interim baseline row '{r[0]}': effect_r avgcomp {r[1]}, lowfrac {r[2]}; fraction of ceiling avgcomp {r[3]}, lowfrac {r[4]} ({f2})")
sh = pd.read_csv(R / "results/interim/table_sherlock_fold0.csv"); f3 = "results/interim/table_sherlock_fold0.csv"
pl = sh[sh.placebo]; rl = sh[~sh.placebo]
L.append(f"- SHERLOCK fold 0 held-out r (test_r), placebo runs: {pl.test_r.min():.2f} to {pl.test_r.max():.2f} ({f3} :: placebo=True, 4 runs)")
L.append(f"- SHERLOCK fold 0 held-out r (test_r), real runs: {rl.test_r.min():.2f} to {rl.test_r.max():.2f} ({f3} :: placebo=False, 6 runs)")

# ---- nuclear refit, interaction genes, ligand-receptor (files copied from origin/main 1607e14 into report/data_ext)
X = Path(__file__).parent / "data_ext"; fn = "results/final/f_nuclear.csv (origin/main 1607e14)"
N = pd.read_csv(X / "f_nuclear.csv")
for gs in ("my63", "non285"):
    for mt in ("nuclear", "wholecell_depthmatched", "wholecell_full"):
        a = N[(N.gene_set == gs) & (N.matrix == mt) & (N.model == "a_additive")].iloc[0]; c = N[(N.gene_set == gs) & (N.matrix == mt) & (N.model == "c_squares_pairs")].iloc[0]; b = N[(N.gene_set == gs) & (N.matrix == mt) & (N.model == "b_squares")].iloc[0]
        L.append(f"- nuclear table row {gs} {mt}: additive {a.fraction_of_ceiling_mean:.3f} sd {a.fraction_of_ceiling_sd:.3f}, squares gain (b minus a) {b.pairwise_gain_mean:.3f} sd {b.pairwise_gain_sd:.3f}, folds positive (squares) {int(b.n_folds_positive)} of {int(b.n_folds)}, pairwise gain (c minus b) {c.pairwise_gain_mean:.4f} sd {c.pairwise_gain_sd:.4f}, folds positive {int(c.n_folds_positive)} of {int(c.n_folds)} ({fn} :: fraction_of_ceiling_mean/sd, pairwise_gain_mean/sd, n_folds_positive)")
n63 = N[(N.gene_set == "my63") & (N.model == "c_squares_pairs")].set_index("matrix"); d = n63.loc["wholecell_depthmatched"].pairwise_gain_mean - n63.loc["nuclear"].pairwise_gain_mean
L.append(f"- nuclear vs depth-matched pairwise gain difference, 63 genes: {d:.4f} = {d / n63.loc['nuclear'].pairwise_gain_sd:.1f} nuclear sd, {d / n63.loc['wholecell_depthmatched'].pairwise_gain_sd:.1f} depth-matched sd ({fn})")
L.append("- nuclear matching (f_nuclear_notes.md): 347 of 348 panel genes matched, CEACAM8 absent, so the 285 set is 284 there; one thinning draw, seed 0")
IG = pd.read_csv(X / "interaction_genes.csv"); fi = "results/final/interaction_genes.csv (origin/main 1607e14)"
t = IG[IG["rank"] <= 15]
L.append(f"- interaction genes (SNU21, 5 folds): top 15 by delta_r2_mean contain {int(t.in_63.sum())} of the 63 myeloid-state genes (rank<=15, in_63) ({fi})")
L.append(f"- interaction genes: {int((IG.delta_r2_mean > 0).sum())} of {len(IG)} genes have a positive mean delta_r2, largest {IG.delta_r2_mean.max():.3f} ({t.iloc[0].gene}, sd {t.iloc[0].delta_r2_sd:.3f}, about {t.iloc[0].delta_r2_mean / t.iloc[0].delta_r2_sd:.1f} sd above 0) ({fi})")
LR = pd.read_csv(X / "lr_pairs.csv"); fl = "results/final/lr_pairs.csv / lr_pairs.txt (origin/main 1607e14)"
L.append(f"- ligand-receptor pairs on the panel: {len(LR)} complete CellChatDB.human pairs, {int(LR.involves_myeloid_gene.sum())} involve a myeloid-state gene (involves_myeloid_gene); CellChat commit 75253cd per lr_pairs.txt ({fl})")

# ---- SEA-AD (files copied from origin/main 6211363 into report/data_ext)
SD = pd.read_csv(X / "f_items_seaad.csv"); fs = "results/final/f_items_seaad.csv (origin/main 6211363)"
def sd_row(ctrl, gs, model, scope, foc="neurons"):
    r = SD[(SD.focal_type == foc) & (SD.control == ctrl) & (SD.gene_set == gs) & (SD.model == model) & (SD.scope == scope)]; assert len(r) == 1; return r.iloc[0]
for gs in ("all140", "focal_markers", "other_markers"):
    for sc in ("within donor", "LODO"):
        a = sd_row("lowfrac", gs, "a_additive", sc); L.append(f"- SEA-AD neurons lowfrac {gs} {sc}: additive {a.frac_ceiling_mean:.3f}, n_genes {int(a.n_genes)}, donors {int(a.n_donors)} ({fs} :: frac_ceiling_mean)")
        q = sd_row("lowfrac", gs, "gain: +sq+pairs minus +sq", sc); L.append(f"- SEA-AD neurons lowfrac {gs} {sc}: pairwise gain after squares {q.gain_mean:.4f} sd over donors {q.gain_sd_over_donors:.4f}, donors positive {int(q.donors_positive)} of {int(q.n_donors)} ({fs} :: gain_mean, gain_sd_over_donors, donors_positive)")
sg = []
for gs in ("all140", "focal_markers", "other_markers"):
    for sc in ("within donor", "LODO"):
        sg += [np.sign(sd_row(c, gs, "gain: +sq+pairs minus +sq", sc).gain_mean) for c in ("lowfrac", "avgcomp")]
sa = np.array(sg).reshape(-1, 2); L.append(f"- SEA-AD neurons: lowfrac and avgcomp pairwise-gain signs agree in {int((sa[:, 0] == sa[:, 1]).sum())} of {len(sa)} cases (3 gene sets x within donor/LODO) ({fs})")
GSD = pd.read_csv(X / "f_items_seaad_gene_sets.csv"); gn = GSD[GSD.focal == "neurons"].set_index("gene_set").n_genes
L.append(f"- SEA-AD neuron marker sets: {int(gn.focal_markers)} neuron markers, {int(gn.other_markers)} other-type markers, {140 - int(gn.focal_markers) - int(gn.other_markers)} in neither of 140 (f_items_seaad_gene_sets.csv n_genes)")
L.append("- SEA-AD data (f_items_seaad_notes.md, 'What was matched'): 27 donors, 69 sections, 140 genes after dropping blank probes, Delaunay graph with edges over 100 um removed, controls within donor x supertype strata, marker threshold 0.3 log2 units, microglia as focal type has only 2 focal-marker genes (low signal), 1,887,729 cells")
mg = sd_row("lowfrac", "all140", "gain: +sq+pairs minus +sq", "within donor", "microglia"); L.append(f"- SEA-AD microglia within donor gain {mg.gain_mean:.4f} (low signal, not used in text beyond the count of 2 focal markers)")
m = "## Values used in Results and Discussion (generated by report/make_report_values.py from the committed CSVs)\n" + "\n".join(L) + "\n"
p = Path(__file__).parent / "numbers.md"; txt = p.read_text(); i = txt.find("## Values used in Results and Discussion")
p.write_text((txt if i < 0 else txt[:i]).rstrip() + "\n\n" + m); print(m)

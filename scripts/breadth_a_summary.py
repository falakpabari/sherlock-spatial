"""Breadth suite, direction A summary from results/breadth/<dataset>/raw/*.csv (written by scripts/breadth_a.py): per-unit table, summary, sparse survey table, placebo and the claim 1 / 2 verdicts (docs/PREREGISTRATION_BREADTH.md).
Unit = donor; unit value = mean over its sections of the mean over the 5 repeats of R2 / ceiling (as niche-project notebooks/10_cortex_neurons.ipynb). Loss = within minus LOSO (points of fraction, x100 in the table).
Context recovery = (oracle - LOSO) / (within - LOSO) from the unit means; undefined ('no loss to recover') when within - LOSO < 0.03; per-unit range over the units whose own loss is >= 0.03.
Placebo p = (1 + #{placebo fractions >= real fraction}) / (1 + number of shuffles). MELANOMA (simvi_melanoma, simvi_melanoma/tcd8): LOSO-type columns use the all-cells scoring (primary; *_tiles = the 5-tile scoring), only units with >= 100 focal cells; loss and context recovery use the units with a valid within score AND LOSO score.
cosmx_nsclc and gbm are summarised as melanoma.
Usage: python3 scripts/breadth_a_summary.py {seaad,zenodo,simvi_melanoma,simvi_melanoma/tcd8,cosmx_nsclc,gbm}"""
import sys, numpy as np, pandas as pd
from pathlib import Path
HERE = Path(__file__).resolve().parent.parent; DS = sys.argv[1]; D = HERE / "results/breadth" / DS; R = D / "raw"
MEL = DS.startswith(("simvi_melanoma", "cosmx_nsclc", "gbm"))   # all-cells LOSO primary, tiles beside it, >= 100 focal cells per unit
def unit(df, scoring="all"):
    if "scoring" in df: df = df[df.scoring == scoring]
    return df.groupby(["donor", "section"]).fraction.mean().groupby("donor").mean()
U = pd.DataFrame({"within": unit(pd.read_csv(R / "within.csv")), "loso": unit(pd.read_csv(R / "loso.csv"))}); U["loss"] = U.within - U.loso
if (R / "oracle.csv").exists(): U["oracle_ctx"] = unit(pd.read_csv(R / "oracle.csv"))
for nm, f in (("survey10", 0.10), ("survey3", 0.03), ("survey1", 0.01)):
    if (R / f"{nm}.csv").exists(): U[f"sparse_{int(round(f * 100))}pct"] = unit(pd.read_csv(R / f"{nm}.csv"))
if MEL:
    for nm, col in (("loso", "loso_tiles"), ("oracle", "oracle_ctx_tiles"), ("survey10", "sparse_10pct_tiles"), ("survey3", "sparse_3pct_tiles"), ("survey1", "sparse_1pct_tiles")):
        U[col] = unit(pd.read_csv(R / f"{nm}.csv"), "tiles")
    U["loss_tiles"] = U.within - U.loso_tiles
U["context_recovery"] = np.where(U.loss >= 0.03, (U.oracle_ctx - U.loso) / U.loss.where(U.loss >= 0.03), np.nan); sec = pd.read_csv(D / "sections.csv"); sec = sec[sec.scored_unit] if MEL else sec; U["n_sections"] = sec.groupby("donor").size().reindex(U.index).values; U["focal_cells"] = sec.groupby("donor").focal.sum().reindex(U.index).values
U.index.name = "donor"; U.round(5).to_csv(D / "A_per_unit.csv"); w, l, o = U.within.mean(), U.loso.mean(), U.oracle_ctx.mean(); loss = w - l; V = U.dropna(subset=["within", "loso"]) if MEL else U
if MEL: loss = float(V.loss.mean()) if len(V) else np.nan
rec = ((V.oracle_ctx.mean() - V.loso.mean()) / loss if MEL else (o - l) / loss) if loss >= 0.03 else np.nan; v = U.context_recovery.dropna()
P = None
PF = R / "placebo.csv" if (R / "placebo.csv").exists() else R / "placebo.csv.gz"
if PF.exists():
    pl = pd.read_csv(PF); pu = pl.groupby(["shuffle", "donor", "section"]).fraction.mean().groupby(["shuffle", "donor"]).mean(); pf = pu.groupby("shuffle").mean(); n = len(pf); cnt = int((pf >= w).sum()); p = (1 + cnt) / (1 + n)
    pd.DataFrame({"shuffle": pf.index, "placebo_fraction": pf.values}).to_csv(D / "A_placebo.csv", index=False); P = dict(placebo_mean=float(pf.mean()), placebo_sd=float(pf.std(ddof=1)), placebo_max=float(pf.max()), n_shuffles=n, n_ge_real=cnt, p=float(p))
S = dict(dataset=DS, n_units=len(U), n_sections=int(sec.shape[0]), focal_cells=int(sec.focal.sum()), within=w, loso=l, loss=loss, loss_points=100 * loss, units_with_loss_ge_0p10=int((U.loss >= 0.10).sum()), oracle_ctx=o, context_recovery=rec, context_recovery_unit_min=float(v.min()) if len(v) else np.nan, context_recovery_unit_max=float(v.max()) if len(v) else np.nan, n_units_recovery_defined=len(v))
if MEL:
    S.update(n_units_within=int(U.within.notna().sum()), n_units_loso=int(U.loso.notna().sum()), n_units_loss=len(V), within_paired=float(V.within.mean()), loso_paired=float(V.loso.mean()), oracle_paired=float(V.oracle_ctx.mean()))
    Vt = U.dropna(subset=["within", "loso_tiles"]); lt = float(Vt.loss_tiles.mean()); S.update(loso_tiles=float(U.loso_tiles.mean()), loso_tiles_paired=float(Vt.loso_tiles.mean()), oracle_tiles_paired=float(Vt.oracle_ctx_tiles.mean()), loss_tiles=lt, loss_points_tiles=100 * lt, units_with_loss_tiles_ge_0p10=int((Vt.loss_tiles >= 0.10).sum()), oracle_ctx_tiles=float(U.oracle_ctx_tiles.mean()), context_recovery_tiles=float((Vt.oracle_ctx_tiles.mean() - Vt.loso_tiles.mean()) / lt) if lt >= 0.03 else np.nan)
    for c in ("sparse_10pct_tiles", "sparse_3pct_tiles", "sparse_1pct_tiles"): S[c] = float(U[c].mean())
for c in [c for c in U.columns if c.startswith("sparse_") and not c.endswith("_tiles")]: S[c] = U[c].mean(); S[c + "_share_of_oracle_gain"] = (U[c].mean() - l) / (o - l) if o - l > 0 else np.nan
if P: S.update(P)
n1 = int(U.within.notna().sum()); n2 = len(V)
if P: S["claim1"] = "cannot be decided (fewer than 5 units)" if n1 < 5 else ("holds" if (w > P["placebo_mean"] and P["p"] < 0.05) else "does not hold")
else: S["claim1"] = "cannot be decided (placebo not run)"
S["claim2"] = "cannot be decided (claim 1 does not hold or fewer than 5 units)" if (n2 < 5 or not S["claim1"].startswith("holds")) else ("holds" if loss >= 0.10 else "does not hold")
pd.DataFrame([S]).to_csv(D / "A_summary.csv", index=False)
if (D / "raw/survey_disc_counts.csv").exists():
    dc = pd.read_csv(D / "raw/survey_disc_counts.csv"); dc = dc[dc.section.isin(sec.section)] if MEL else dc; g = dc.groupby("rate").agg(n_sections=("section", "size"), labelled_per_100um_disc_median_of_section_medians=("labelled_per_100um_disc_median", "median"), section_median_min=("labelled_per_100um_disc_median", "min"), section_median_max=("labelled_per_100um_disc_median", "max"),
        labelled_per_100um_disc_mean_of_section_means=("labelled_per_100um_disc_mean", "mean"), annulus_labelled_mean=("annulus_labelled_mean", "mean"), annulus_empty_share=("annulus_empty_share", "mean"), ring_empty_share=("ring_empty_share", "mean")).reset_index(); g.to_csv(D / "A_survey_disc_counts.csv", index=False)
    dc.to_csv(D / "A_per_section_disc_counts.csv", index=False)
pd.set_option("display.width", 250); print(pd.Series(S).to_string())

"""Breadth suite: the two SECOND READINGS of docs/PREREGISTRATION_BREADTH.md (amendment, third entry; added after the cortex and melanoma results were seen; registered readings do not change).
S2 sample count: sample = held-out unit; focal cells = all focal cells of the unit; ceiling = within-sample direction A ceiling (sections.csv ceiling_mean, the mean over the 5 repeats), mean over the unit's sections.
A dataset is 'insufficient' for direction A when fewer than 5 units have ceiling > 0 AND >= 500 focal cells. S1: claim 1 also needs within > 0.
Writes results/breadth/second_readings.csv (one row per dataset) and second_readings_samples.csv (one row per unit). Usage: python3 scripts/breadth_second_readings.py"""
import pandas as pd
from pathlib import Path
B = Path(__file__).resolve().parent.parent / "results/breadth"; MIN_CELLS, MIN_UNITS = 500, 5
rows, units = [], []
for ds in ("seaad", "zenodo", "simvi_melanoma", "cosmx_nsclc", "cosmx_nsclc/myeloid", "gbm"):   # gbm: 4480 GBM, analysed before the preregistration
      # the last is the POST HOC myeloid second reading (amendment, fourth entry)
    if not (B / ds / "A_summary.csv").exists(): continue
    s = pd.read_csv(B / ds / "sections.csv", dtype={"donor": str}); a = pd.read_csv(B / ds / "A_summary.csv").iloc[0]
    u = s.groupby("donor").agg(sections=("section", "size"), focal_cells=("focal", "sum"), ceiling=("ceiling_mean", "mean")).reset_index()
    u["ceiling_positive"] = u.ceiling > 0; u["at_least_500_focal"] = u.focal_cells >= MIN_CELLS; u["counts"] = u.ceiling_positive & u.at_least_500_focal; u.insert(0, "dataset", ds); units.append(u)
    n = int(u["counts"].sum())
    second = "cannot be decided" if a.claim1.startswith("cannot") else ("holds" if (a.claim1 == "holds" and a.within > 0) else "does not hold")
    rows.append(dict(dataset=ds, units_total=len(u), units_positive_ceiling_and_500_focal=n, direction_A_validity="insufficient" if n < MIN_UNITS else "sufficient", within=a.within, claim1_registered=a.claim1, claim1_second_within_above_0=second))
pd.concat(units).to_csv(B / "second_readings_samples.csv", index=False, float_format="%.5f"); T = pd.DataFrame(rows); T.to_csv(B / "second_readings.csv", index=False); print(T.to_string())
for u in units:
    if (~u["counts"]).any() and u.dataset.iloc[0] in ("simvi_melanoma", "cosmx_nsclc", "cosmx_nsclc/myeloid", "gbm"): print(u.to_string(index=False))

"""Bar chart: additive-model fraction of noise ceiling by gene set, within SNU21 and leave-one-patient-out.
Reads results/final/f_items_summary.csv (control lowfrac, ridge alpha 1.0, metric frac_contrast;
additive score = column score_a_mean of the gain_pairs_after_squares rows)."""
from pathlib import Path
import pandas as pd, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
HERE = Path(__file__).resolve().parent
d = pd.read_csv(HERE.parent.parent / "results/final/f_items_summary.csv")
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
ax.spines[["top", "right"]].set_visible(False); fig.tight_layout(); fig.savefig(HERE / "additive_fraction_ceiling.png", dpi=200)
print(within, lopo)

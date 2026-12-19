"""Followup figures for stage D and E6 (reads results/pooled_probation/stage_d/*.csv)."""
import numpy as np, pandas as pd
from pathlib import Path
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
HERE = Path(__file__).resolve().parent.parent; plt.rcParams.update({"font.size": 12})
D = pd.read_csv(HERE / "results/pooled_probation/stage_d/f_items_seaad_followup_per_donor.csv"); D = D[(D.control == "lowfrac") & (D.alpha == 1.0) & (D.gain == "gain: +sq+pairs minus +sq")]
gl = {"all140": "all 140 genes\n(decision set)", "focal_markers": "focal (neuron)\nmarkers (91)", "other_markers": "other-type\nmarkers (24)"}
fig, axs = plt.subplots(1, 2, figsize=(13, 5.6)); rng = np.random.default_rng(0)
for ax, scope in zip(axs, ("within donor", "LODO")):
    d_ = D[D.scope == scope]
    for j, g in enumerate(gl):
        v = d_[d_.gene_set == g]; ax.bar(j, v.value.mean(), 0.6, yerr=v.value.std(ddof=1), capsize=5, color="#9ab6d6", edgecolor="k"); ax.scatter(j + rng.uniform(-0.18, 0.18, len(v)), v.value, s=22, c=np.where(v.value > 0, "#2a7d4f", "#b03a2e"), zorder=3, edgecolor="k", linewidth=0.3)
    lo, hi = ax.get_ylim(); ax.set_ylim(lo, hi + 0.15 * (hi - lo))
    for j, g in enumerate(gl): v = d_[d_.gene_set == g]; ax.text(j, 0.97, f"{int((v.value > 0).sum())}/{len(v)} donors > 0", ha="center", va="top", fontsize=11, transform=ax.get_xaxis_transform())
    ax.axhline(0, color="k", lw=1); ax.set_xticks(range(len(gl))); ax.set_xticklabels(list(gl.values())); ax.set_ylabel("gain after squares: score(c) - score(b)\n(contrast r / ceiling; bar mean +- sd over donors)")
    ax.set_title(("Within donor (pooled out-of-fold, 5 block folds)" if scope == "within donor" else "Leave-one-donor-out") + "\nneurons, lowfrac, ridge alpha 1.0; threshold 20 of 27", fontsize=12)
fig.tight_layout(); (HERE / "figures/followup").mkdir(parents=True, exist_ok=True); fig.savefig(HERE / "figures/followup/f_gain_cortex_followup.png", dpi=150); plt.close(fig)
I = pd.read_csv(HERE / "results/pooled_probation/stage_d/interaction_genes_cortex.csv").head(15)[::-1]; col = {"focal marker": "#0072B2", "other-type marker": "#D55E00", "neither": "#999999"}
fig, ax = plt.subplots(figsize=(8, 6.2)); ax.barh(I.gene, I.delta_r2_within_mean, xerr=I.delta_r2_within_sd_over_donors, color=[col[c] for c in I.marker_class], capsize=3, ecolor="k")
ax.axvline(0, color="k", lw=0.8); ax.set_xlabel("held-out R$^2$ (+squares+pairs) minus R$^2$ (+squares)\nmean +- sd over 27 donors (within donor, 5 block folds)")
from matplotlib.patches import Patch; ax.legend(handles=[Patch(color=v, label=k) for k, v in col.items()], loc="lower right", fontsize=11); ax.set_title("Cortex interaction genes, top 15 of 140 (neurons)", fontsize=12)
fig.tight_layout(); fig.savefig(HERE / "figures/followup/interaction_genes_cortex.png", dpi=150); plt.close(fig)

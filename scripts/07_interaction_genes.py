"""Interaction genes and ligand-receptor pairs on SNU21, same setup as scripts/05_f_items.py (ridge alpha 1.0, lowfrac controls, block holdout 5x5 tiles 20 percent, repeats 0..4 x seeds 0,1,2).
Interaction genes: per-gene held-out R2 gain of c (+squares+pairs) over b (+squares) on the full 348 panel (R2 vs held-cell mean, per gene, per fold, mean over seeds then folds).
Ligand-receptor pairs (with --cellchat-dir): CellChatDB.human pairs whose ligand and receptor genes are all on the panel.
Usage: python scripts/07_interaction_genes.py [--seeds 0,1,2] [--cellchat-dir DIR with interaction.csv and complex.csv exported from CellChatDB.human.rda]"""
import sys, argparse, time, warnings
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad
from sklearn.linear_model import Ridge
warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(HERE))
from spatialkit.holdout import holdout_block
from sherlock_spatial.data import INPUT, MYELOID_63, lcpm
from sherlock_spatial.models import design
ap = argparse.ArgumentParser(); ap.add_argument("--seeds", default="0,1,2"); ap.add_argument("--cellchat-dir", default=None, help="dir with interaction.csv and complex.csv exported from CellChatDB.human.rda"); args = ap.parse_args()
SEEDS = [int(s) for s in args.seeds.split(",")]; NREP = 5; MIN_HELD = 30; NT = ("myeloid", "microglia"); DESIGNS = ["a_additive", "b_squares", "c_squares_pairs"]; ALPHA = 1.0; CTRL = "lowfrac"; P = "SNU21"
OUT = HERE / "results"; FIG = HERE / "figures"; OUT.mkdir(exist_ok=True); FIG.mkdir(exist_ok=True)
T0 = time.time()
A_all = ad.read_h5ad(INPUT); A_all = A_all[(A_all.obs.patient.astype(str) == P).values].copy()   # SNU21 only; holdouts are drawn per patient section so this is equivalent
genes = np.array(A_all.var_names); types = list(A_all.uns["neighbor_types"]); nm = [i for i, t in enumerate(types) if t not in NT]
g63 = pd.read_csv(MYELOID_63)["gene"].tolist()
keepmask = (A_all.obs[f"pert_{CTRL}"] != "drop").values; A = A_all[keepmask]; lab = A.obs[f"pert_{CTRL}"].astype(str).values
F = A.obsm["neighbor_fractions"][:, nm]; sec = A_all.obs["section"].astype(str).values; xy = A_all.obsm["spatial"]
def folds():  # (rep, seed, train, held) over kept cells, exactly as scripts/05_f_items.py (single patient)
    for seed in SEEDS:
        for rep in range(NREP):
            held_all = holdout_block(xy, rep, grid=5, fraction=0.2, seed=seed)  # one section (SNU21)
            assert len(set(sec)) == 1
            held = held_all[keepmask]; yield rep, seed, ~held, held

Xs = A.X; Y = lcpm(Xs.toarray().astype(np.float64) if hasattr(Xs, "toarray") else np.asarray(Xs, np.float64)); dl = []
def r2g(Yh, Pm): sst = ((Yh - Yh.mean(0)) ** 2).sum(0); return 1 - ((Yh - Pm) ** 2).sum(0) / np.maximum(sst, 1e-12)
byrep = {rep: [] for rep in range(NREP)}
for rep, seed, train, held in folds():
    r = {}
    for dn in ["b_squares", "c_squares_pairs"]: X = design(F, dn); r[dn] = r2g(Y[held], Ridge(alpha=ALPHA).fit(X[train], Y[train]).predict(X[held]))
    byrep[rep].append(np.c_[r["b_squares"], r["c_squares_pairs"]])
Rr = np.stack([np.mean(byrep[rep], 0) for rep in range(NREP)])   # fold x gene x (b, c)
D = Rr[:, :, 1] - Rr[:, :, 0]; df = pd.DataFrame(dict(gene=genes, delta_r2_mean=D.mean(0), delta_r2_sd=D.std(0, ddof=1), r2_squares_mean=Rr[:, :, 0].mean(0), r2_squares_pairs_mean=Rr[:, :, 1].mean(0), n_folds_positive=(D > 0).sum(0), in_63=np.isin(genes, g63)))
df = df.sort_values("delta_r2_mean", ascending=False).reset_index(drop=True); df["rank"] = np.arange(1, len(df) + 1); df.to_csv(OUT / "interaction_genes.csv", index=False)
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
t = df.head(15)[::-1]; fig, ax = plt.subplots(figsize=(7, 5)); c = np.where(t.in_63, "#0072B2", "#E69F00")
ax.barh(t.gene, t.delta_r2_mean, xerr=t.delta_r2_sd, color=c, capsize=2, ecolor="k")
ax.set_xlabel("held-out R$^2$ (+squares+pairs) minus R$^2$ (+squares)\nmean +- sd over 5 folds"); ax.axvline(0, color="k", lw=0.8)
from matplotlib.patches import Patch; ax.legend(handles=[Patch(color="#0072B2", label="in 63 myeloid-state set"), Patch(color="#E69F00", label="not in 63 set")], loc="lower right")
fig.tight_layout(); fig.savefig(FIG / "interaction_genes.png", dpi=150); plt.close(fig)
print(df.head(15).round(5).to_string(), "\ntop15 in 63:", int(df.head(15).in_63.sum()), "| total in 63", int(df.in_63.sum()), "| genes with mean delta>0", int((df.delta_r2_mean > 0).sum()), flush=True)


if args.cellchat_dir:
    D = Path(args.cellchat_dir); inter = pd.read_csv(D / "interaction.csv", index_col=0); cx = pd.read_csv(D / "complex.csv", index_col=0).fillna("")
    subs = {str(k): [str(x) for x in r if str(x) != ""] for k, r in cx.iterrows()}; units = lambda n: subs.get(str(n), [str(n)])
    panel = set(genes) | {"CEACAM8"}; panel = set(pd.read_csv(HERE / "results/myeloid_detection_fraction_per_gene.csv", index_col=0).index) if (HERE / "results/myeloid_detection_fraction_per_gene.csv").exists() else set(genes)
    my = set(g63); recs = []
    for name, r in inter.iterrows():
        lu, ru = units(r["ligand"]), units(r["receptor"])
        if all(g in panel for g in lu) and all(g in panel for g in ru):
            recs.append(dict(interaction=name, ligand=r["ligand"], receptor=r["receptor"], ligand_genes="+".join(lu), receptor_genes="+".join(ru), annotation=r["annotation"], pathway=r["pathway_name"],
                             ligand_in_63=any(g in my for g in lu), receptor_in_63=any(g in my for g in ru), involves_myeloid_gene=any(g in my for g in lu + ru)))
    L = pd.DataFrame(recs); L.to_csv(OUT / "lr_pairs.csv", index=False)
    print("interactions in DB", len(inter), "complete pairs", len(L), "involving 63 myeloid-state gene", int(L.involves_myeloid_gene.sum()), "unique ligand genes", len({g for x in L.ligand_genes for g in x.split("+")}), "unique receptor genes", len({g for x in L.receptor_genes for g in x.split("+")}), "version values", inter["version"].unique()[:5] if "version" in inter else None)
print("DONE", time.time() - T0)

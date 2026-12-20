"""Interaction genes on any F-suite input (same method as scripts/07_interaction_genes.py: per-gene held-out R2 gain of c (+squares+pairs) over b (+squares), ridge alpha 1.0, lowfrac controls,
block holdout 5x5 tiles 20 percent, repeats 0..4 x seeds 0,1,2, mean over seeds then folds) plus top-15 enrichment tests (hypergeometric, population = the gene set, as scripts/followup_e_summary.py).
Gene sets: other_285 (authors' split, primary; 63 myeloid-state = focal), and rule A / rule B 'other' and 'focal' sets from results/gene_sets_reference.csv (tissue gbm, xenium_window_exploratory).
Usage: python scripts/spillover_5_interaction.py --inputs a.h5ad,b.h5ad --labels a,b --out-prefix PATH"""
import sys, argparse, warnings, numpy as np, pandas as pd, anndata as ad
from pathlib import Path
from scipy.stats import hypergeom
from sklearn.linear_model import Ridge
warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(HERE))
from spatialkit.holdout import holdout_block
from sherlock_spatial.data import MYELOID_63, SPILLOVER_285, lcpm
from sherlock_spatial.models import design
ap = argparse.ArgumentParser(); ap.add_argument("--inputs"); ap.add_argument("--labels"); ap.add_argument("--out-prefix"); ap.add_argument("--seeds", default="0,1,2"); a = ap.parse_args()
SEEDS = [int(s) for s in a.seeds.split(",")]; NT = ("myeloid", "microglia"); ref = pd.read_csv(HERE / "results/gene_sets_reference.csv"); ref = ref[ref.tissue == "gbm"].set_index("gene")
g63 = set(pd.read_csv(MYELOID_63).gene); g285 = set(pd.read_csv(SPILLOVER_285).gene); allr = []; allt = []
def r2g(Yh, Pm): sst = ((Yh - Yh.mean(0)) ** 2).sum(0); return 1 - ((Yh - Pm) ** 2).sum(0) / np.maximum(sst, 1e-12)
for path, lbl in zip(a.inputs.split(","), a.labels.split(",")):
    A_all = ad.read_h5ad(path); genes = np.array(A_all.var_names); types = list(A_all.uns["neighbor_types"]); nm = [i for i, t in enumerate(types) if t not in NT]
    keep = (A_all.obs["pert_lowfrac"] != "drop").values; A = A_all[keep]; F = A.obsm["neighbor_fractions"][:, nm]; xy = A_all.obsm["spatial"]; X = A.X; Y = lcpm(X.toarray().astype(np.float64) if hasattr(X, "toarray") else np.asarray(X, np.float64))
    XB, XC = design(F, "b_squares"), design(F, "c_squares_pairs"); by = {r: [] for r in range(5)}
    for seed in SEEDS:
        for rep in range(5):
            held = holdout_block(xy, rep, grid=5, fraction=0.2, seed=seed)[keep]; tr = ~held
            rb = r2g(Y[held], Ridge(alpha=1.0).fit(XB[tr], Y[tr]).predict(XB[held])); rc = r2g(Y[held], Ridge(alpha=1.0).fit(XC[tr], Y[tr]).predict(XC[held])); by[rep].append(rc - rb)
    D = np.stack([np.mean(by[r], 0) for r in range(5)]); df = pd.DataFrame(dict(matrix=lbl, gene=genes, delta_r2_mean=D.mean(0), delta_r2_sd=D.std(0, ddof=1), n_folds_positive=(D > 0).sum(0)))
    df["rank"] = df.delta_r2_mean.rank(ascending=False, method="first").astype(int); df = df.sort_values("rank"); allr.append(df); top = df.head(15).gene.values
    sets = {"other_285 (authors, primary)": g285, "focal_63 (authors)": g63}
    for rule, col in (("A", "rule_a_threshold_set"), ("B", "rule_b_rank_set")):
        for kind in ("other", "focal"): sets[f"{kind} rule {rule} (xenium_window_exploratory)"] = set(ref.index[(ref[col] == kind)])
    for sname, S in sets.items():
        S = S & set(genes); K = len(S); kk = len(S & set(top)); N = len(genes)
        allt.append(dict(matrix=lbl, set=sname, set_size=K, n_genes=N, top_n=15, in_top=kk, share_in_top15=kk / 15, expected=15 * K / N, p_enrichment=hypergeom.sf(kk - 1, N, K, 15), p_depletion=hypergeom.cdf(kk, N, K, 15)))
    print(lbl, "top15:", list(top), flush=True)
pd.concat(allr).to_csv(a.out_prefix + "_genes.csv", index=False); T = pd.DataFrame(allt); T.to_csv(a.out_prefix + "_top15.csv", index=False); pd.set_option("display.width", 250); print(T.round(4).to_string(index=False))

"""Reference gene sets for both tissues, one trimmed-mean rule (paper step 2).
Rule: focal marker if (max focal-type mean) - (max other-type mean) >= 1.0 log2; other marker is the mirror; else neither.
Trimmed mean = scipy trim_mean(x, 0.25): central 50% of cells (25% cut each tail), applied per gene per type. For the Allen file the
trimmed means are precomputed by Allen (trim fraction not verified from Allen documentation); for GBM we compute them with 0.25.
CORTEX: Allen SEA-AD MTG trimmed_means.csv; supertype -> subclass mean; focal = 18 neuronal subclasses, other = Astro Oligo OPC Endo VLMC Micro.PVM.
GBM: NO independent scRNA reference with non-myeloid cells was obtainable (matched Sonpatki scRNA = myeloid only; GBmap h5ad 8.1 GB).
 Fallback (NOT independent of the modeled data): per-type trimmed means from the 2,000-cell all-cell-type SNU21 Xenium window.
Usage: python3 -I scripts/gene_sets_reference.py TRIMMED_MEANS_CSV NOTEBOOK_DATA_DIR   (NOTEBOOK_DATA_DIR holds snu21/window_*.npy)"""
import sys, re, hashlib, numpy as np, pandas as pd
from pathlib import Path
from scipy.stats import trim_mean
HERE = Path(__file__).resolve().parent.parent; D = 1.0; TRIM = 0.25
def label(diff): return np.where(diff >= D, "focal", np.where(diff <= -D, "other", "neither"))

# ---- cortex
tm = pd.read_csv(sys.argv[1], index_col=0)
sha = hashlib.sha256(open(sys.argv[1], "rb").read()).hexdigest()
panel = pd.read_csv(HERE / "results/followup/interaction_genes_cortex.csv").gene.tolist()
old = pd.read_csv(HERE / "results/f_items_seaad_gene_sets.csv"); old = old[old.focal == "neurons"].set_index("gene_set").genes.str.split().to_dict()
sub = pd.Series([re.sub(r"_\d+$", "", c) for c in tm.columns], index=tm.columns)
NON = ["Astro", "Oligo", "OPC", "Endo", "VLMC", "Micro.PVM"]
sm = tm.loc[panel].T.groupby(sub).mean().T
neu = [c for c in sm.columns if c not in NON]
fm, om = sm[neu].max(1), sm[NON].max(1); df = fm - om
C = pd.DataFrame(dict(tissue="cortex", gene=panel, prior_set=["focal" if g in old["focal_markers"] else "other" if g in old["other_markers"] else "neither" for g in panel],
    reference_set=label(df.loc[panel].values), reference_independent="yes", reference="Allen SEA-AD MTG trimmed_means.csv sha256=" + sha[:16],
    max_focal_mean=fm.loc[panel].values, max_other_mean=om.loc[panel].values, diff=df.loc[panel].values))

# ---- GBM
auth = {g: "myeloid_state_63" for g in pd.read_csv(HERE / "results/myeloid_state_63_genes.csv").gene}
auth.update({g: "other_285" for g in pd.read_csv(HERE / "results/spillover_285_genes.csv").gene})
nb = Path(sys.argv[2]); X = np.load(nb / "snu21/window_expr.npy"); M = pd.read_csv(nb / "snu21/window_meta.csv"); genes = open(nb / "snu21/genes.txt").read().split()
cnt = M.cell_type.value_counts(); types = [t for t in cnt.index if cnt[t] >= 30]
mu = pd.DataFrame({t: trim_mean(X[(M.cell_type == t).values], TRIM, axis=0) for t in types}, index=genes)
FOC = ["microglia", "myeloid"]; OTH = [t for t in types if t not in FOC]
fm, om = mu[FOC].max(1), mu[OTH].max(1); df = fm - om
rows = []
for g in sorted(auth):
    if g in mu.index: rows.append((g, label(df[[g]].values)[0], fm[g], om[g], df[g]))
    else: rows.append((g, "not_in_reference", np.nan, np.nan, np.nan))
G = pd.DataFrame(rows, columns=["gene", "reference_set", "max_focal_mean", "max_other_mean", "diff"])
G.insert(0, "tissue", "gbm"); G.insert(2, "prior_set", G.gene.map(auth))
G["reference_independent"] = "NO (SNU21 Xenium window, 2000 cells, same section as modeled data)"
G["reference"] = "SNU21 Xenium window trimmed means; focal=microglia+myeloid; other=" + "+".join(OTH) + " (types<30 cells dropped)"
R = pd.concat([C, G], ignore_index=True); R.to_csv(HERE / "results/gene_sets_reference.csv", index=False, float_format="%.4f")

def kappa(a, b):
    ct = pd.crosstab(a, b); n = ct.values.sum(); po = np.trace(ct.reindex(index=ct.index, columns=ct.index, fill_value=0).values) / n
    pe = (ct.sum(1).reindex(ct.index.union(ct.columns), fill_value=0) * ct.sum(0).reindex(ct.index.union(ct.columns), fill_value=0)).sum() / n**2
    return (po - pe) / (1 - pe)
print("cortex sha256", sha); print("cortex ref sizes", C.reference_set.value_counts().to_dict(), "prior", C.prior_set.value_counts().to_dict())
print(pd.crosstab(C.prior_set, C.reference_set))
Gi = G[G.reference_set != "not_in_reference"]; print("GBM genes in ref", len(Gi), "of", len(G), "missing", G[G.reference_set == "not_in_reference"].gene.tolist())
print("GBM ref sizes", Gi.reference_set.value_counts().to_dict()); ct = pd.crosstab(Gi.prior_set, Gi.reference_set); print(ct); ct.to_csv(HERE / "results/gene_sets_gbm_contingency_xenium_window.csv")
A = set(Gi[Gi.prior_set == "myeloid_state_63"].gene); F = set(Gi[Gi.reference_set == "focal"].gene)
print("authors63 in ref", len(A), "recovered", len(A & F), "ref focal", len(F), "jaccard", len(A & F) / len(A | F))
a = (Gi.prior_set == "myeloid_state_63").map({True: "f", False: "o"}); b = (Gi.reference_set == "focal").map({True: "f", False: "o"}); print("kappa focal vs not", kappa(a, b))
print("window types", types, "focal", FOC)

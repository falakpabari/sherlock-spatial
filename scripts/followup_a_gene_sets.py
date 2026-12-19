"""Followup stage A: cortex marker sets from the independent Allen human MTG SEA-AD snRNA-seq reference (not from the MERFISH data).
Input: trimmed_means.csv (per-supertype trimmed mean of log-normalized CPM; Allen Brain Map SEA-AD MTG 10x taxonomy).
Rule (fixed here, before any new model run): subclass mean = mean of its supertype trimmed means (24 subclasses: 19 neuronal, 6... see SUBCLASS map).
Neuron (focal) marker  : max over neuronal subclasses - max over the 6 non-neuronal types >= D.
Other-type marker      : max over the 6 non-neuronal types - max over neuronal subclasses >= D.   D = 1.0 (2-fold in log2 units).
Genes meeting both: none by construction; the check is kept. Panel = the 140 non-blank MERFISH genes.
Usage: python3 scripts/followup_a_gene_sets.py TRIMMED_MEANS_CSV MERFISH_H5AD"""
import sys, re, numpy as np, pandas as pd, h5py
from pathlib import Path
HERE = Path(__file__).resolve().parent.parent; D = 1.0
URL = "https://allen-brain-map-cms-802451596237-us-west-2.s3.amazonaws.com/SEA-AD/trimmed_means.csv"
tm = pd.read_csv(sys.argv[1], index_col=0); f = h5py.File(sys.argv[2], "r"); panel = [x.decode() for x in f["var"]["_index"][:] if "blank" not in x.decode().lower()]
NONNEU = {"Astro": "astrocyte", "Oligo": "oligodendrocyte", "OPC": "OPC", "Endo": "endothelial", "VLMC": "VLMC", "Micro.PVM": "microglia"}
sub = pd.Series([re.sub(r"_\d+$", "", c) for c in tm.columns], index=tm.columns)
missing = [g for g in panel if g not in tm.index]; P = tm.loc[[g for g in panel if g in tm.index]]
sm = P.T.groupby(sub).mean().T                                         # genes x subclass
neu = [c for c in sm.columns if c not in NONNEU]; non = list(NONNEU)
nmax, omax = sm[neu].max(1), sm[non].max(1); dn = nmax - omax
sets = {"focal_markers": dn >= D, "other_markers": -dn >= D}; both = sets["focal_markers"] & sets["other_markers"]
rows = []
for g in P.index:
    for s, m in sets.items():
        if m[g] and not both[g]:
            if s == "focal_markers": top = P.loc[g, [c for c in P.columns if sub[c] in neu]].sort_values(ascending=False).head(5)
            else: top = P.loc[g, [c for c in P.columns if sub[c] in NONNEU]].sort_values(ascending=False).head(3)
            rows.append(dict(gene=g, set=s, source_table="trimmed_means.csv (Allen SEA-AD MTG 10x reference, per-supertype trimmed mean log-normalized CPM)", source_url=URL,
                             evidence=f"max_neuronal_subclass={nmax[g]:.2f} max_nonneuronal_type={omax[g]:.2f} diff={dn[g]:.2f}; top supertypes: " + ";".join(f"{k}={v:.2f}" for k, v in top.items())))
R = pd.DataFrame(rows); R.to_csv(HERE / "results/pooled_probation/stage_d/seaad_gene_sets_reference.csv", index=False)
old = pd.read_csv(HERE / "results/f_items_seaad_gene_sets.csv"); old = old[old.focal == "neurons"].set_index("gene_set").genes.str.split().to_dict()
oF, oO = set(old["focal_markers"]), set(old["other_markers"]); nF = set(R[R.set == "focal_markers"].gene); nO = set(R[R.set == "other_markers"].gene)
print("panel", len(panel), "missing from reference", len(missing), missing); print("new focal", len(nF), "new other", len(nO), "both", int(both.sum()), "neither", len(P) - len(nF) - len(nO))
oN = set(panel) - oF - oO; nN = set(P.index) - nF - nO
lab = lambda g, a, b, c: "focal" if g in a else "other" if g in b else "neither"
ct = pd.crosstab(pd.Series({g: lab(g, oF, oO, 0) for g in panel}, name="old"), pd.Series({g: lab(g, nF, nO, 0) if g in P.index else "not_in_reference" for g in panel}, name="new")); print(ct)
ct.to_csv(HERE / "results/pooled_probation/stage_d/gene_sets_overlap_contingency.csv")

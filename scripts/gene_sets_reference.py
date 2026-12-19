"""Reference gene sets for both tissues (paper step 2). Two rules, both reported; which to adopt is for Lingting.
RULE A (threshold): focal marker if (max focal-type mean) - (max other-type mean) >= 1.0 log2; other marker is the mirror; else neither.
RULE B (rank): for each type t on one side, the 10 panel genes with the largest (mean_t - max over the opposite-side types); focal set = union of
 the focal types' top-10 lists, other set = union of the other-side types' lists; genes in both sets dropped (set to neither). No tuning of threshold or trim.
Trimmed mean = scipy trim_mean(x, 0.25): central 50% of cells (25% cut each tail). Allen trimmed_means.csv is precomputed by Allen (trim fraction not verified).
CORTEX: Allen SEA-AD MTG trimmed_means.csv (external reference); supertype -> subclass mean; focal = 18 neuronal subclasses, other = Astro Oligo OPC Endo VLMC Micro.PVM.
GBM primary split: the authors' 63 myeloid-state / 285 other (outside knowledge; not computed here).
GBM xenium_window_exploratory: per-type trimmed means from the 2,000-cell all-cell-type SNU21 Xenium window; same data family as the modeled data, EXPLORATORY only.
GBM GBmap (CELLxGENE Census) split: NOT produced; Census gene-restricted reads exceeded the 100 MB cap (see docs/GENE_SETS.md).
Usage: python3 -I scripts/gene_sets_reference.py TRIMMED_MEANS_CSV NOTEBOOK_DATA_DIR   (NOTEBOOK_DATA_DIR holds snu21/window_*.npy)"""
import sys, re, hashlib, numpy as np, pandas as pd
from pathlib import Path
from scipy.stats import trim_mean
HERE = Path(__file__).resolve().parent.parent; D = 1.0; TRIM = 0.25; TOPK = 10

def rule_a(fm, om):
    d = fm - om; return pd.Series(np.where(d >= D, "focal", np.where(d <= -D, "other", "neither")), index=fm.index)

def rule_b(mu, foc, oth):
    """mu: genes x types. Returns Series focal/other/neither by the rank rule."""
    F, O = set(), set()
    for t in foc: F |= set((mu[t] - mu[oth].max(1)).nlargest(TOPK).index)
    for t in oth: O |= set((mu[t] - mu[foc].max(1)).nlargest(TOPK).index)
    both = F & O
    return pd.Series(["neither" if g in both else "focal" if g in F else "other" if g in O else "neither" for g in mu.index], index=mu.index), len(both)

def kappa(a, b):
    ct = pd.crosstab(a, b); lv = ct.index.union(ct.columns); ct = ct.reindex(index=lv, columns=lv, fill_value=0); n = ct.values.sum()
    po = np.trace(ct.values) / n; pe = (ct.sum(1) * ct.sum(0)).sum() / n**2; return (po - pe) / (1 - pe)

def block(df, tissue, source, prior, foc, oth):
    mu = df; a = rule_a(mu[foc].max(1), mu[oth].max(1)); b, nboth = rule_b(mu, foc, oth)
    out = pd.DataFrame(dict(tissue=tissue, gene=mu.index, prior_set=prior.reindex(mu.index).values, ref_source=source, rule_a_threshold_set=a.values, rule_b_rank_set=b.values,
        max_focal_mean=mu[foc].max(1).values, max_other_mean=mu[oth].max(1).values, diff=(mu[foc].max(1) - mu[oth].max(1)).values))
    print(tissue, source, "genes", len(mu), "focal types", foc, "other types", oth)
    print(" rule A", a.value_counts().to_dict(), " rule B", b.value_counts().to_dict(), "(B both-list genes dropped:", nboth, ")")
    print(" A vs B contingency (rows A, cols B)"); print(pd.crosstab(a, b))
    fa, fb = set(a[a == "focal"].index), set(b[b == "focal"].index); oa, ob = set(a[a == "other"].index), set(b[b == "other"].index)
    print(" focal overlap", len(fa & fb), "of A", len(fa), "B", len(fb), "jaccard", round(len(fa & fb) / max(1, len(fa | fb)), 3), "| other overlap", len(oa & ob), "of A", len(oa), "B", len(ob), "jaccard", round(len(oa & ob) / max(1, len(oa | ob)), 3))
    return out

def agree(out, label, col):
    g = out[out[col].notna() & (out.prior_set.isin(["myeloid_state_63", "other_285"]))]
    ct = pd.crosstab(g.prior_set, g[col]); print(" authors vs", label); print(ct)
    A = set(g[g.prior_set == "myeloid_state_63"].gene); F = set(g[g[col] == "focal"].gene)
    print("  recovered", len(A & F), "of", len(A), "ref focal", len(F), "jaccard", round(len(A & F) / len(A | F), 3),
          "kappa focal-vs-not", round(kappa((g.prior_set == "myeloid_state_63").map({True: "f", False: "o"}), (g[col] == "focal").map({True: "f", False: "o"})), 3))
    return ct

# ---- cortex
tm = pd.read_csv(sys.argv[1], index_col=0)
sha = hashlib.sha256(open(sys.argv[1], "rb").read()).hexdigest(); print("cortex trimmed_means.csv sha256", sha)
panel = pd.read_csv(HERE / "results/pooled_probation/stage_d/interaction_genes_cortex.csv").gene.tolist()
old = pd.read_csv(HERE / "results/f_items_seaad_gene_sets.csv"); old = old[old.focal == "neurons"].set_index("gene_set").genes.str.split().to_dict()
prior = pd.Series({g: "focal" if g in old["focal_markers"] else "other" if g in old["other_markers"] else "neither" for g in panel})
sub = pd.Series([re.sub(r"_\d+$", "", c) for c in tm.columns], index=tm.columns)
NON = ["Astro", "Oligo", "OPC", "Endo", "VLMC", "Micro.PVM"]
sm = tm.loc[panel].T.groupby(sub).mean().T; neu = [c for c in sm.columns if c not in NON]
C = block(sm, "cortex", "allen_seaad_trimmed_means_sha256_" + sha[:12], prior, neu, NON)
print(" old (data-driven) vs A"); print(pd.crosstab(C.prior_set, C.rule_a_threshold_set)); print(" old vs B"); print(pd.crosstab(C.prior_set, C.rule_b_rank_set))

# ---- GBM, xenium_window_exploratory (NOT an external reference)
auth = {g: "myeloid_state_63" for g in pd.read_csv(HERE / "results/myeloid_state_63_genes.csv").gene}
auth.update({g: "other_285" for g in pd.read_csv(HERE / "results/spillover_285_genes.csv").gene})
nb = Path(sys.argv[2]); X = np.load(nb / "snu21/window_expr.npy"); M = pd.read_csv(nb / "snu21/window_meta.csv"); genes = open(nb / "snu21/genes.txt").read().split()
cnt = M.cell_type.value_counts(); types = [t for t in cnt.index if cnt[t] >= 30]
mu = pd.DataFrame({t: trim_mean(X[(M.cell_type == t).values], TRIM, axis=0) for t in types}, index=genes)
FOC = ["microglia", "myeloid"]; OTH = [t for t in types if t not in FOC]
G = block(mu, "gbm", "xenium_window_exploratory", pd.Series(auth), FOC, OTH)
miss = sorted(set(auth) - set(mu.index)); print("authors genes not in window panel", miss)
G = pd.concat([G, pd.DataFrame(dict(tissue="gbm", gene=miss, prior_set=[auth[g] for g in miss], ref_source="xenium_window_exploratory", rule_a_threshold_set="not_in_reference", rule_b_rank_set="not_in_reference"))], ignore_index=True)
ca = agree(G, "xenium_window_exploratory rule A", "rule_a_threshold_set"); cb = agree(G, "xenium_window_exploratory rule B", "rule_b_rank_set")
pd.concat([ca.assign(rule="A"), cb.assign(rule="B")]).to_csv(HERE / "results/gene_sets_gbm_contingency_xenium_window_exploratory.csv")
pd.concat([C, G], ignore_index=True).to_csv(HERE / "results/gene_sets_reference.csv", index=False, float_format="%.4f")
print("window types", types)

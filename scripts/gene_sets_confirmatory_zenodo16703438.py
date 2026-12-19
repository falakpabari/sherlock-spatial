"""Gene sets for the confirmatory test on Zenodo 16703438 (Xenium AD brain, 366-gene panel). Same code (rule_a, rule_b, TRIM-free subclass means, D=1.0, TOPK=10) as scripts/gene_sets_reference.py,
applied to the panel genes present in the Allen SEA-AD MTG trimmed_means.csv (sha256 e6355e0ed385a5b75a7fae15d80a0d1e6dbec5dec21c881d86f019cbd8d5e6d0). Markers come from the Allen table only, never from this dataset's expression.
focal = the 18 neuronal subclasses, other = Astro Oligo OPC Endo VLMC Micro.PVM (as in gene_sets_reference.py). Panel genes missing from the Allen table are excluded (listed with set 'not_in_allen').
Usage: python3 -I scripts/gene_sets_confirmatory_zenodo16703438.py TRIMMED_MEANS_CSV PANEL_TXT   (PANEL_TXT = one gene per line, the var_names of processed_xenium_slides.h5ad)
Writes results/gene_sets_confirmatory_zenodo16703438.csv"""
import sys, re, hashlib, numpy as np, pandas as pd
from pathlib import Path
HERE = Path(__file__).resolve().parent.parent; D = 1.0; TOPK = 10

def rule_a(fm, om):
    d = fm - om; return pd.Series(np.where(d >= D, "focal", np.where(d <= -D, "other", "neither")), index=fm.index)

def rule_b(mu, foc, oth):
    F, O = set(), set()
    for t in foc: F |= set((mu[t] - mu[oth].max(1)).nlargest(TOPK).index)
    for t in oth: O |= set((mu[t] - mu[foc].max(1)).nlargest(TOPK).index)
    both = F & O
    return pd.Series(["neither" if g in both else "focal" if g in F else "other" if g in O else "neither" for g in mu.index], index=mu.index), len(both)

tm = pd.read_csv(sys.argv[1], index_col=0); sha = hashlib.sha256(open(sys.argv[1], "rb").read()).hexdigest(); assert sha == "e6355e0ed385a5b75a7fae15d80a0d1e6dbec5dec21c881d86f019cbd8d5e6d0", sha
panel = [g for g in open(sys.argv[2]).read().split()]; present = [g for g in panel if g in tm.index]; missing = [g for g in panel if g not in tm.index]
print("panel", len(panel), "present in Allen", len(present), "missing", len(missing), missing)
sub = pd.Series([re.sub(r"_\d+$", "", c) for c in tm.columns], index=tm.columns); NON = ["Astro", "Oligo", "OPC", "Endo", "VLMC", "Micro.PVM"]
sm = tm.loc[present].T.groupby(sub).mean().T; neu = [c for c in sm.columns if c not in NON]; assert len(neu) == 18 and all(n in sm.columns for n in NON), (neu, list(sm.columns))
a = rule_a(sm[neu].max(1), sm[NON].max(1)); b, nboth = rule_b(sm, neu, NON)
out = pd.DataFrame(dict(gene=sm.index, rule_a_set=a.values, rule_b_set=b.values, max_focal_mean=sm[neu].max(1).values, max_other_mean=sm[NON].max(1).values)); out["diff"] = out.max_focal_mean - out.max_other_mean
out["ref_source"] = "allen_seaad_trimmed_means_sha256_" + sha[:12]
out = pd.concat([out, pd.DataFrame(dict(gene=missing, rule_a_set="not_in_allen", rule_b_set="not_in_allen", ref_source="allen_seaad_trimmed_means_sha256_" + sha[:12]))], ignore_index=True)
print("rule A", a.value_counts().to_dict(), "| rule B", b.value_counts().to_dict(), "(B both-list genes dropped:", nboth, ")")
out.to_csv(HERE / "results/gene_sets_confirmatory_zenodo16703438.csv", index=False, float_format="%.4f")

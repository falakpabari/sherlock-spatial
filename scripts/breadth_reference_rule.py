"""Breadth suite: marker rules A and B on a Bruker CosMx-Cell-Profiles reference (net mean counts per type; negative-probe subtracted).
Fixed before any model run (docs/PREREGISTRATION_BREADTH.md).
Scale: x = mean counts of a gene in a reference type. Contrast of group F (focal) against the rest: d = log2((top_F + 1) / (top_other + 1)), top_F = max of x over the
reference types in F, top_other = max of x over all reference types NOT in F (tumour/malignancy types stay on the other side).
RULE A: focal marker if d >= 1; other marker if d <= -1; else neither.
RULE B: for the focal group, the 10 genes with largest d; for each other-side type t, the 10 genes with the largest log2((x_t + 1) / (top_F + 1)); focal set = the focal top-10,
 other set = union of the other-type top-10 lists; genes in both sets are set to neither.
Only panel genes present in the reference are scored. Reference types with fewer than MIN_REF_CELLS cells (cellcounts file) are dropped from both sides.
Inputs PROFILES.csv and CELLCOUNTS.csv are in data/bruker_cosmx/ after `python3 -I scripts/breadth_fetch_reference.py` (not committed).
LINEAGE FALLBACK (preregistration Amendment A2): --lineages '{lineage: [reference types]}' --lineage-focal NAME regroups the kept types into lineages (cell-count-weighted mean of net means), then applies
 the same rules with focal = that lineage and other = each remaining non-empty lineage; writes OUT_PREFIX_lineage_marker_counts.csv and OUT_PREFIX_gene_sets_lineage_NAME.csv (gene, rule_a_set, rule_b_set).
Usage: python3 -I scripts/breadth_reference_rule.py PROFILES.csv CELLCOUNTS.csv PANEL_GENES.txt OUT_PREFIX --groups '{...}' [--min-ref-cells 100]
Writes OUT_PREFIX_marker_counts.csv (one row per candidate focal group, the groups in GROUPS below chosen by --groups json) and OUT_PREFIX_gene_sets_<group>.csv for --emit GROUP."""
import sys, json, argparse, numpy as np, pandas as pd
D = 1.0; TOPK = 10
def contrast(P, F, others):
    tf = P[F].max(1); to = P[others].max(1); return np.log2((tf + 1) / (to + 1)), tf, to
def lineage_profiles(P, cc, lineages):
    """Amendment A2 aggregation: per lineage the cell-count-weighted mean of the net mean counts of its types, x_L = sum(n_t x_t) / sum(n_t); P holds only the types that passed the min-cells filter."""
    out = {L: (P[t] * cc.reindex(t).values).sum(1) / cc.reindex(t).sum() for L, types in lineages.items() for t in [[x for x in types if x in P.columns]] if t}
    return pd.DataFrame(out, index=P.index)
def rule_a(d): return pd.Series(np.where(d >= D, "focal", np.where(d <= -D, "other", "neither")), index=d.index)
def rule_b(P, F, others):
    d, tf, _ = contrast(P, F, others); foc = set(d.nlargest(TOPK).index); oth = set()
    for t in others: oth |= set(np.log2((P[t] + 1) / (tf + 1)).nlargest(TOPK).index)
    both = foc & oth; s = pd.Series("neither", index=P.index); s[list(foc - both)] = "focal"; s[list(oth - both)] = "other"; return s
if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("profiles"); ap.add_argument("cellcounts"); ap.add_argument("panel"); ap.add_argument("out")
    ap.add_argument("--min-ref-cells", type=int, default=100); ap.add_argument("--groups", default=None, help="json {candidate name: [reference types]}"); ap.add_argument("--emit", default=None)
    ap.add_argument("--lineages", default=None, help="json {lineage: [reference types]} (Amendment A2)"); ap.add_argument("--lineage-focal", default=None)
    a = ap.parse_args()
    P = pd.read_csv(a.profiles, index_col=0); cc = pd.read_csv(a.cellcounts).set_index("cell_type").num_cells
    keep = [t for t in P.columns if cc.get(t, 0) >= a.min_ref_cells]; P = P[keep]
    panel = [g.strip() for g in open(a.panel).read().split("\n") if g.strip() and not g.lower().startswith("negprb")]; P = P.loc[[g for g in panel if g in P.index]]
    if a.lineages:
        L = lineage_profiles(P, cc, json.loads(a.lineages)); F = [a.lineage_focal]; oth = [t for t in L.columns if t not in F]; d, _, _ = contrast(L, F, oth); A = rule_a(d); B = rule_b(L, F, oth)
        row = dict(candidate="lineage " + a.lineage_focal, ref_types="+".join(t for t in json.loads(a.lineages)[a.lineage_focal] if t in P.columns), other_lineages="+".join(oth), n_panel_in_ref=len(P), ruleA_focal=int((A == "focal").sum()), ruleA_other=int((A == "other").sum()), ruleB_focal=int((B == "focal").sum()), ruleB_other=int((B == "other").sum()))
        pd.DataFrame([row]).to_csv(f"{a.out}_lineage_marker_counts.csv", index=False); pd.DataFrame(dict(gene=P.index, rule_a_set=A.values, rule_b_set=B.values)).to_csv(f"{a.out}_gene_sets_lineage_{a.lineage_focal}.csv", index=False); print(pd.Series(row).to_string()); sys.exit(0)
    groups = json.loads(a.groups); rows = []
    for name, F in groups.items():
        F = [t for t in F if t in P.columns]
        if not F: rows.append(dict(candidate=name, n_panel_in_ref=len(P), note="type dropped (under min ref cells)")); continue
        oth = [t for t in P.columns if t not in F]; d, _, _ = contrast(P, F, oth); A = rule_a(d); B = rule_b(P, F, oth)
        rows.append(dict(candidate=name, ref_types="+".join(F), n_panel_in_ref=len(P), ruleA_focal=int((A == "focal").sum()), ruleA_other=int((A == "other").sum()), ruleB_focal=int((B == "focal").sum()), ruleB_other=int((B == "other").sum())))
        if a.emit == name: pd.DataFrame(dict(gene=P.index, d=d.values, rule_a_set=A.values, rule_b_set=B.values)).to_csv(f"{a.out}_gene_sets_{name}.csv", index=False, float_format="%.4f")
    pd.DataFrame(rows).to_csv(f"{a.out}_marker_counts.csv", index=False); print(pd.DataFrame(rows).to_string())

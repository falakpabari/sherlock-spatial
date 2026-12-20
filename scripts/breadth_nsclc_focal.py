"""Breadth suite, NSCLC focal-type rule and gene sets (docs/PREREGISTRATION_BREADTH.md, 'The NSCLC focal-type rule' and Amendment A2). Reads labels, counts per type and the gene list only; no model, no expression analysis.
Marker rules are the functions / CLI of scripts/breadth_reference_rule.py. Writes results/breadth/nsclc_focal_rule.csv and into results/breadth/cosmx_nsclc/: celltype_counts.csv, panel_genes.txt, reference_marker_counts.csv,
reference_gene_sets_<focal>.csv (set membership only), reference_lineage_marker_counts.csv and reference_gene_sets_lineage_<lineage>.csv (if the fine type has < 15 rule A focal markers), focal_choice.json.
Usage: NSCLC_DATA=... python3 scripts/breadth_nsclc_focal.py"""
import sys, json, subprocess, hashlib, pandas as pd
from pathlib import Path
HERE = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(HERE / "scripts"))
from breadth_nsclc_data import load_obs, data_dir, coarse, SLIDES, CANDIDATE_LABELS, LINEAGE_LABELS
OUT = HERE / "results/breadth/cosmx_nsclc"; OUT.mkdir(parents=True, exist_ok=True); REF = HERE / "results/breadth_reference"
PROF, CC = HERE / "data/bruker_cosmx/LungCancer_6k.profiles.csv", HERE / "data/bruker_cosmx/LungCancer_6k.cellcounts.csv"
def rule(*extra): subprocess.run([sys.executable, "-I", str(HERE / "scripts/breadth_reference_rule.py"), str(PROF), str(CC), str(OUT / "panel_genes.txt"), str(OUT / "reference"), *extra], check=True)
genes = pd.read_csv(Path(data_dir()) / SLIDES[0] / "genes.csv").iloc[:, 0].tolist(); (OUT / "panel_genes.txt").write_text("\n".join(genes) + "\n")
o = load_obs(); ct = pd.crosstab(o.cell_type, o.patient); ct["total"] = ct.sum(1); ct.to_csv(OUT / "celltype_counts.csv")
pd.crosstab(o["sample"], o.patient).to_csv(OUT / "slide_patient_cells.csv")
cmap = json.load(open(REF / "nsclc_candidate_map.json")); rule("--groups", json.dumps(cmap)); M = pd.read_csv(OUT / "reference_marker_counts.csv").set_index("candidate")
pats = sorted(o.patient.astype(str).unique()); rows = []
for cand, labels in CANDIDATE_LABELS.items():
    per = o[o.cell_type.isin(labels)].patient.astype(str).value_counts().reindex(pats, fill_value=0); n = int(per.sum()); n200 = int((per >= 200).sum())
    rows.append(dict(candidate=cand, he_labels="+".join(labels), focal_cells=n, **{f"cells_{p}": int(per[p]) for p in pats}, patients_ge_200=n200, eligible=bool(n >= 5000 and n200 >= 5), ruleA_focal=M.ruleA_focal.get(cand), ruleA_other=M.ruleA_other.get(cand), ruleB_focal=M.ruleB_focal.get(cand), ruleB_other=M.ruleB_other.get(cand), n_panel_in_ref=int(M.n_panel_in_ref.iloc[0])))
T = pd.DataFrame(rows); E = T[T.eligible & T.ruleA_focal.notna()].sort_values(["ruleA_focal", "focal_cells", "candidate"], ascending=[False, False, True])
T["chosen"] = T.candidate == (E.candidate.iloc[0] if len(E) else ""); T.to_csv(OUT.parent / "nsclc_focal_rule.csv", index=False); print(T.to_string())
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
if not len(E): json.dump(dict(focal=None, verdict="cannot be decided (no eligible candidate)"), open(OUT / "focal_choice.json", "w")); sys.exit(0)
F = E.candidate.iloc[0]; r = E.iloc[0]; slug = F.replace(" ", "_")
def members(path):   # set membership only (no Bruker-derived values are committed)
    d = pd.read_csv(path)[["gene", "rule_a_set", "rule_b_set"]]; d.to_csv(path, index=False)
rule("--groups", json.dumps({F: cmap[F]}), "--emit", F); pd.DataFrame(M.reset_index()).to_csv(OUT / "reference_marker_counts.csv", index=False)
fine = OUT / f"reference_gene_sets_{F}.csv"; fine.rename(OUT / f"reference_gene_sets_{slug}.csv"); fine = OUT / f"reference_gene_sets_{slug}.csv"; members(fine)
def passes(path):
    d = pd.read_csv(path); return {k: bool((d[k] == "focal").sum() >= 15 and (d[k] == "other").sum() >= 15) for k in ("rule_a_set", "rule_b_set")}
choice = dict(focal=F, he_labels=CANDIDATE_LABELS[F], ruleA_focal=int(r.ruleA_focal), ruleA_other=int(r.ruleA_other), focal_cells=int(r.focal_cells), n_panel=len(genes), n_panel_in_ref=int(r.n_panel_in_ref), lineage=None, lineage_retry=False, lineage_pass=False)
gs, B_labels, gs_pass = fine, CANDIDATE_LABELS[F], passes(fine)
if int(r.ruleA_focal) < 15:
    lm = json.load(open(HERE / "results/breadth_reference/nsclc_lineage_map.json"))
    L = next(k for k, v in LINEAGE_LABELS.items() if all(x in v for x in CANDIDATE_LABELS[F])); rule("--lineages", json.dumps(lm), "--lineage-focal", L)
    lf = OUT / f"reference_gene_sets_lineage_{L}.csv"; q = pd.read_csv(OUT / "reference_lineage_marker_counts.csv").iloc[0]; p = passes(lf)
    choice.update(lineage=L, lineage_retry=True, lineage_ruleA_focal=int(q.ruleA_focal), lineage_ruleA_other=int(q.ruleA_other), lineage_pass=p["rule_a_set"])
    if p["rule_a_set"]: gs, B_labels, gs_pass = lf, LINEAGE_LABELS[L], p
    else: gs_pass = dict(rule_a_set=False, rule_b_set=False)
choice.update(B_focal_labels=B_labels, B_cells="lineage" if choice["lineage_pass"] else "fine type", gene_sets_file=gs.name, gene_sets_pass=gs_pass, gene_sets_sha256=sha(gs))
json.dump(choice, open(OUT / "focal_choice.json", "w"), indent=1); print(json.dumps(choice, indent=1))

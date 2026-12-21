"""Breadth suite: interaction genes with base-rate enrichment, dataset-general (the old scripts/07_interaction_genes.py is GBM/SNU21-specific and is not edited).
Per-gene held-out R2 gain of design c (+squares+pairs) over b (+squares) (R2 vs the held-cell mean, per gene; ridge alpha 1.0, lowfrac controls), within unit (5 block folds: gain per fold, mean over folds) and leave-one-unit-out, mean over units;
the top 15 genes by mean gain are tested for enrichment (one-sided hypergeometric against the base rate = panel genes in the set / panel genes) in the reference marker sets of rule A (threshold) and rule B (rank), focal and other side, as in
scripts/followup_e_summary.py (E6). A set enters only if it has at least 15 genes on its side (stop rule). Descriptive; never enters a claim.
  seaad : per-gene deltas are the stored quantity of scripts/followup_e_cortex_exploratory.py (results/cortex_exploratory/interaction_genes_exploratory.csv, identical definition and data) -> only the test is run here.
  zenodo: per-gene deltas are computed here from prepared_neurons.npz with the same recipe as followup_e (the confirmatory run did not store them).
Writes results/breadth/<dataset>/interaction_genes.csv (per gene) and interaction_enrichment.csv.
  gbm   : same recipe as zenodo on $GBM_CACHE/prepared_myeloid.npz (written by scripts/breadth_b_gbm.py: the direction B cells, labels, folds and 9 non-focal columns); sets = the authors' myeloid-state 63 / other 285 (PRIMARY GBM split, rule "authors") and rules A and B of results/gene_sets_reference.csv (tissue gbm, xenium_window_exploratory); a side under 15 genes is flagged by the stop rule.
Usage: python3 scripts/breadth_interaction_genes.py {seaad,zenodo,gbm}"""
import sys, time, warnings, numpy as np, pandas as pd
from pathlib import Path
from scipy.stats import hypergeom
warnings.filterwarnings("ignore"); HERE = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(HERE)); DS = sys.argv[1]; OUT = HERE / "results/breadth" / DS; OUT.mkdir(parents=True, exist_ok=True); TOP = 15; T0 = time.time()
if DS == "seaad":
    IG = pd.read_csv(HERE / "results/cortex_exploratory/interaction_genes_exploratory.csv"); ref = pd.read_csv(HERE / "results/gene_sets_reference.csv"); ref = ref[ref.tissue == "cortex"].set_index("gene"); ca, cb = "rule_a_threshold_set", "rule_b_rank_set"; IG["rule_a"] = IG.gene.map(ref[ca]); IG["rule_b"] = IG.gene.map(ref[cb]); SRC = "stored (followup_e)"
else:
    from sherlock_spatial.models import design
    import os
    Z = np.load(Path(os.environ["GBM_CACHE"]) / "prepared_myeloid.npz" if DS == "gbm" else Path.home() / "Desktop/BMCS4480/sherlock-spatial-data/external/zenodo_16703438/prepared_neurons.npz", allow_pickle=True); X = Z["X"]; genes = list(Z["genes"]); TYPES = list(Z["types"]); donor = Z["donor"].astype(str); sup = Z["sup"].astype(str); C = Z["C"].astype(np.float64); hold = Z["hold"]
    FOC = [int(k) for k in Z["foc"]] if DS == "gbm" else [TYPES.index("excitatory neuron"), TYPES.index("inhibitory neuron")]; nf = [k for k in range(len(TYPES)) if k not in FOC]; non = [TYPES[k] for k in nf]; F = C / C.sum(1, keepdims=True); Fn = F[:, nf]; THR, Q, MIN_STRATUM, MIN_CELLS, MIN_DONORS, ALPHA = 0.10, 0.10, 20, 200, 3, 1.0
    def pl(r):
        pres = sorted([(r[i], non[i]) for i in range(len(non)) if r[i] >= THR], key=lambda z: -z[0]); return "none" if not pres else pres[0][1] if len(pres) == 1 else "+".join(sorted([pres[0][1], pres[1][1]]))
    pair = np.array([pl(r) for r in Fn]); cnt_ = pd.crosstab(pair, donor); supported = set(cnt_.index[(cnt_ >= MIN_CELLS).sum(1) >= MIN_DONORS]) - {"none"}
    stratum = pd.Series(donor).astype(str) + "|" + pd.Series(sup); s = pd.Series(Fn.sum(1)); thr = s.groupby(stratum.values).transform(lambda g: np.quantile(g, Q) if len(g) >= MIN_STRATUM else -np.inf); ctrl = (s <= thr).values
    lab = np.where(ctrl, "NTC", np.where(np.isin(pair, list(supported)), pair, "drop")); use = lab != "drop"   # lowfrac controls exactly as scripts/confirmatory_zenodo16703438.py
    Ds = {dn: design(Fn, dn) for dn in ("b_squares", "c_squares_pairs")}; dons = sorted(set(donor), key=(str if DS == "gbm" else int))
    def aug(M): return np.c_[np.ones(len(M)), M]
    def solve(XtX, XtY): P = np.eye(XtX.shape[0]) * ALPHA; P[0, 0] = 0; return np.linalg.solve(XtX + P, XtY)
    def r2g(Yh, Pm): sst = ((Yh - Yh.mean(0)) ** 2).sum(0); return 1 - ((Yh - Pm) ** 2).sum(0) / np.maximum(sst, 1e-12)
    XA = {}; suff = {dn: {} for dn in Ds}
    for p in dons:
        ii = np.where((donor == p) & use)[0]; XA[p] = (ii, {dn: aug(Ds[dn][ii]) for dn in Ds}); Y = X[ii].astype(np.float64)
        for dn in Ds: suff[dn][p] = (XA[p][1][dn].T @ XA[p][1][dn], XA[p][1][dn].T @ Y)
    tot = {dn: (sum(v[0] for v in suff[dn].values()), sum(v[1] for v in suff[dn].values())) for dn in Ds}; Dw, Dl = [], []
    for p in dons:
        ii, Xs = XA[p]; Ys = X[ii].astype(np.float64); fold = []
        for r in range(5):
            h = hold[ii, r]; tr = ~h
            if h.sum() == 0: continue
            pr = {dn: Xs[dn][h] @ solve(Xs[dn][tr].T @ Xs[dn][tr], Xs[dn][tr].T @ Ys[tr]) for dn in Ds}; fold.append(r2g(Ys[h], pr["c_squares_pairs"]) - r2g(Ys[h], pr["b_squares"]))
        Dw.append(np.mean(fold, 0)); pl_ = {dn: Xs[dn] @ solve(tot[dn][0] - suff[dn][p][0], tot[dn][1] - suff[dn][p][1]) for dn in Ds}; Dl.append(r2g(Ys, pl_["c_squares_pairs"]) - r2g(Ys, pl_["b_squares"])); print(f"donor {p} done {(time.time() - T0) / 60:.1f}min", flush=True)
    Dw, Dl = np.stack(Dw), np.stack(Dl)
    if DS == "gbm": ref = pd.read_csv(HERE / "results/gene_sets_reference.csv"); ref = ref[ref.tissue == "gbm"].set_index("gene").rename(columns={"rule_a_threshold_set": "rule_a_set", "rule_b_rank_set": "rule_b_set"})
    else: ref = pd.read_csv(HERE / "results/gene_sets_confirmatory_zenodo16703438.csv").set_index("gene")
    IG = pd.DataFrame(dict(gene=genes, delta_r2_within_mean=Dw.mean(0), delta_r2_within_sd_over_donors=Dw.std(0, ddof=1), donors_positive_within=(Dw > 0).sum(0), n_donors_within=len(Dw), delta_r2_lodo_mean=Dl.mean(0), delta_r2_lodo_sd_over_donors=Dl.std(0, ddof=1), donors_positive_lodo=(Dl > 0).sum(0), n_donors_lodo=len(Dl)))
    IG["rule_a"] = IG.gene.map(ref.rule_a_set); IG["rule_b"] = IG.gene.map(ref.rule_b_set); SRC = "computed here"
    if DS == "gbm": g63 = set(pd.read_csv(HERE / "results/myeloid_state_63_genes.csv").gene); g285 = set(pd.read_csv(HERE / "results/spillover_285_genes.csv").gene); IG["rule_authors"] = np.where(IG.gene.isin(g63), "focal", np.where(IG.gene.isin(g285), "other", "neither"))
IG.to_csv(OUT / "interaction_genes.csv", index=False); n = len(IG); rows = []
for setting, col in (("within", "delta_r2_within_mean"), ("LOSO", "delta_r2_lodo_mean")):
    top = set(IG.sort_values(col, ascending=False).head(TOP).gene)
    for rule in (("authors", "A", "B") if DS == "gbm" else ("A", "B")):
        for kind in ("focal", "other"):
            m = IG[f"rule_{rule.lower()}"] == kind; M = int(m.sum()); k = int(IG[m].gene.isin(top).sum()); stop = M < 15
            rows.append(dict(dataset=DS, setting=setting, rule=rule, set=kind, set_size=M, n_genes=n, top_n=TOP, in_top=k, expected=TOP * M / n, p_enrichment=float(hypergeom.sf(k - 1, n, M, TOP)), p_depletion=float(hypergeom.cdf(k, n, M, TOP)), stop_rule_fewer_than_15=stop, delta_source=SRC))
E = pd.DataFrame(rows); E.to_csv(OUT / "interaction_enrichment.csv", index=False); print(E.round(4).to_string())
if DS == "seaad":
    old = pd.read_csv(HERE / "results/cortex_exploratory/enrichment.csv"); chk = old.assign(setting=old.setting.replace({"lodo": "LOSO"})).merge(E, on=["setting", "rule", "set"], suffixes=("_old", "")); print("max |p_enrichment new - stored E6|:", float((chk.p_enrichment - chk.p_enrichment_old).abs().max()))

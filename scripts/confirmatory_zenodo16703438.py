"""Confirmatory run on Zenodo 16703438, exactly as written in docs/PREREGISTRATION_CONFIRMATORY.md (read it first). Needs prepared_neurons.npz from scripts/prepare_zenodo16703438.py.
Runs, per (control, alpha): real data and the permuted-expression null. Designs a additive, b +squares, c +squares+pairs, c_shuf (pair columns row-shuffled among each donor's cells). LODO: 8 donors. Within donor: 5 block folds, fold r on pooled labels / pooled ceiling.
Writes results/confirmatory/zenodo16703438_{raw,null}_<control>_a<alpha>.csv, zenodo16703438_per_donor.csv, zenodo16703438_summary.csv and RESULT.md.
Usage: python3 -I scripts/confirmatory_zenodo16703438.py PREREG_COMMIT_HASH [DATA_DIR]"""
import sys, time, warnings, numpy as np, pandas as pd
from pathlib import Path
warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(HERE))
from sherlock_spatial.models import design, pool_setup, pool_score, fold_score
PREREG = sys.argv[1]; DD = Path(sys.argv[2]) if len(sys.argv) > 2 else Path.home() / "Desktop/BMCS4480/sherlock-spatial-data/external/zenodo_16703438"
OUT = HERE / "results/confirmatory"; OUT.mkdir(exist_ok=True); T0 = time.time()
def log(m): print(f"[{(time.time() - T0) / 60:.1f}min] {m}", flush=True)
THR, Q, MIN_STRATUM, MIN_CELLS, MIN_DONORS = 0.10, 0.10, 20, 200, 3
BRAAK = {"85": "0", "90": "0", "302": "III", "304": "III", "98": "VI", "99": "VI", "192": "VI", "194": "VI"}
Z = np.load(DD / "prepared_neurons.npz", allow_pickle=True); X = Z["X"]; genes = list(Z["genes"]); TYPES = list(Z["types"]); donor = Z["donor"].astype(str); sup = Z["sup"].astype(str); C = Z["C"].astype(np.float64); hold = Z["hold"]
FOC = [TYPES.index("excitatory neuron"), TYPES.index("inhibitory neuron")]; nf = [k for k in range(len(TYPES)) if k not in FOC]; non = [TYPES[k] for k in nf]; F = C / C.sum(1, keepdims=True); Fn = F[:, nf]
ref = pd.read_csv(HERE / "results/gene_sets_confirmatory_zenodo16703438.csv").set_index("gene"); assert set(genes) == set(ref.index) and len(genes) == 366
GS = {"all366": np.ones(len(genes), bool)}
for rule, col in (("A", "rule_a_set"), ("B", "rule_b_set")):
    for kind in ("focal", "other"): GS[f"{rule}_{kind}"] = np.array([ref.loc[g, col] == kind for g in genes])
log("gene sets " + ", ".join(f"{k}={int(v.sum())}" for k, v in GS.items()) + f"; neurons {len(X)}; donors {sorted(set(donor))}")
def pl(r):
    pres = sorted([(r[i], non[i]) for i in range(len(non)) if r[i] >= THR], key=lambda z: -z[0]); return "none" if not pres else pres[0][1] if len(pres) == 1 else "+".join(sorted([pres[0][1], pres[1][1]]))
pair = np.array([pl(r) for r in Fn]); cnt_ = pd.crosstab(pair, donor); supported = set(cnt_.index[(cnt_ >= MIN_CELLS).sum(1) >= MIN_DONORS]) - {"none"}
stratum = pd.Series(donor).astype(str) + "|" + pd.Series(sup); dm = pd.DataFrame(Fn).groupby(donor).transform("mean").values
SC = {"lowfrac": Fn.sum(1), "avgcomp": np.abs(Fn - dm).sum(1)}; PERT = {}
for c, v in SC.items():
    s = pd.Series(v); thr = s.groupby(stratum.values).transform(lambda g: np.quantile(g, Q) if len(g) >= MIN_STRATUM else -np.inf); PERT[c] = np.where((s <= thr).values, "NTC", np.where(np.isin(pair, list(supported)), pair, "drop"))
log(f"supported labels {len(supported)}: {sorted(supported)}")
DES = ["a_additive", "b_squares", "c_squares_pairs", "c_shuf"]; dons = sorted(set(donor), key=int)
def aug(X_): return np.c_[np.ones(len(X_)), X_]
Ds = {dn: design(Fn, dn) for dn in DES[:3]}; NB = Ds["b_squares"].shape[1] + 1

def run(CTRL, ALPHA, NULL):
    def solve(XtX, XtY): P = np.eye(XtX.shape[0]) * ALPHA; P[0, 0] = 0; return np.linalg.solve(XtX + P, XtY)
    lab = PERT[CTRL]; use = lab != "drop"; names = sorted(set(lab[use]) - {"NTC"}); nl = len(names); idx = {n: i for i, n in enumerate(names)}; li = np.array([idx[x] if x in idx else (nl if x == "NTC" else -1) for x in lab])
    rows = []; suff = {dn: {} for dn in DES}; XA = {}; YD = {}
    for k, p in enumerate(dons):
        ii = np.where((donor == p) & use)[0]; Xs = {dn: aug(Ds[dn][ii]) for dn in DES[:3]}; Xc = Xs["c_squares_pairs"].copy(); sh = np.random.default_rng(7000 + k).permutation(len(ii)); Xc[:, NB:] = Xc[sh][:, NB:]; Xs["c_shuf"] = Xc
        Yd = X[ii].astype(np.float64)
        if NULL: Yd = Yd[np.random.default_rng(9000 + k).permutation(len(ii))]   # expression rows permuted among the cells of each donor (labels and features kept)
        XA[p] = (ii, Xs); YD[p] = Yd
        for dn in DES: suff[dn][p] = (Xs[dn].T @ Xs[dn], Xs[dn].T @ Yd)
    tot = {dn: (sum(v[0] for v in suff[dn].values()), sum(v[1] for v in suff[dn].values())) for dn in DES}
    def emit(scope, p, fold, S, res):
        for dn, o in res.items():
            for g in GS: rc = o[g][0]; cc = S["cl"][g][0]; rows.append(dict(control=CTRL, alpha=ALPHA, null=NULL, gene_set=g, scope=scope, donor=p, braak=BRAAK[p], fold=fold, design=dn, n_labels=S["nk"], r_contrast=rc, ceiling=cc, frac=rc / cc))
    for k, p in enumerate(dons):
        ii, Xs = XA[p]; Ys = YD[p]; lw = li[ii]; holds = [hold[ii, r] for r in range(5)]; cnt = np.sum(holds, 0).astype(float); rs = np.random.default_rng(100 + k)
        Sp = pool_setup(Ys, lw, nl, cnt, GS, np.random.default_rng(1000 + k))
        if Sp is not None:
            for rep, h in enumerate(holds):
                if h.sum() == 0: continue
                tr = ~h; Pf = {}
                for dn in DES:
                    Xd = Xs[dn]
                    if dn == "c_shuf":
                        Xd = Xd.copy()
                        for m in (tr, h): ids = np.where(m)[0]; Xd[ids, NB:] = Xs["c_squares_pairs"][rs.permutation(ids)][:, NB:]
                    B = solve(Xd[tr].T @ Xd[tr], Xd[tr].T @ Ys[tr]); Pf[dn] = Xd[h] @ B
                fs = fold_score(Sp, Ys[h], lw[h], Pf, GS)
                if fs: emit("within", p, rep, Sp, fs[1])
        else: log(f"{CTRL} a{ALPHA} null={NULL}: donor {p} within-donor pooled setup None")
        Sl = pool_setup(Ys, lw, nl, np.ones(len(ii)), GS, np.random.default_rng(5000 + k)); Pl = {}
        for dn in DES: B = solve(tot[dn][0] - suff[dn][p][0], tot[dn][1] - suff[dn][p][1]); Pl[dn] = Xs[dn] @ B
        if Sl is not None: emit("lodo", p, 0, Sl, pool_score(Sl, Ys, Pl, np.ones(len(ii)), GS))
        else: log(f"{CTRL} a{ALPHA} null={NULL}: donor {p} LODO setup None")
        log(f"{CTRL} a{ALPHA} null={NULL}: donor {p} done ({k + 1}/{len(dons)})")
    R = pd.DataFrame(rows); R.to_csv(OUT / f"zenodo16703438_{'null' if NULL else 'raw'}_{CTRL}_a{ALPHA}.csv", index=False); return R

ALL = []
for CTRL, ALPHA in (("lowfrac", 1.0), ("lowfrac", 0.1), ("avgcomp", 1.0), ("avgcomp", 0.1)):
    for NULL in (False, True):
        fp = OUT / f"zenodo16703438_{'null' if NULL else 'raw'}_{CTRL}_a{ALPHA}.csv"; ALL.append(pd.read_csv(fp) if fp.exists() else run(CTRL, ALPHA, NULL))   # existing raw files are reused (resume / summary-only rerun)
R = pd.concat(ALL, ignore_index=True); R["donor"] = R.donor.astype(str)
# permuted-expression null: score = null r / the REAL-data ceiling of the same donor, fold and gene set (a ceiling computed on permuted expression is ~0 and meaningless; same convention as scripts/followup_f_within_design.py)
K_ = ["control", "alpha", "gene_set", "scope", "donor", "fold", "design"]; real_c = R[~R["null"]].set_index(K_).ceiling; nul = R["null"].values
R.loc[nul, "ceiling"] = real_c.reindex(pd.MultiIndex.from_frame(R.loc[nul, K_])).values; R["frac"] = R.r_contrast / R.ceiling

# ---------------- summaries
def per_donor(Rr):   # per (control, alpha, null, gene_set, scope, donor): fractions of ceiling per design (within = mean over folds), r per design
    W = Rr.groupby(["control", "alpha", "null", "gene_set", "scope", "donor", "braak", "design"]).agg(frac=("frac", "mean"), r=("r_contrast", "mean"), ceiling=("ceiling", "mean"), n_folds=("fold", "size")).reset_index()
    fr = W.pivot_table(index=["control", "alpha", "null", "gene_set", "scope", "donor", "braak"], columns="design", values="frac"); rr = W.pivot_table(index=fr.index.names, columns="design", values="r")
    D = fr.add_prefix("frac_").join(rr.add_prefix("r_")).reset_index(); D["gain"] = D.frac_c_squares_pairs - D.frac_b_squares; D["shuffled_gain"] = D.frac_c_shuf - D.frac_b_squares; D["net"] = D.gain - D.shuffled_gain
    D["ceiling"] = W[W.design == "b_squares"].set_index(["control", "alpha", "null", "gene_set", "scope", "donor"]).ceiling.reindex(pd.MultiIndex.from_frame(D[["control", "alpha", "null", "gene_set", "scope", "donor"]])).values; return D
D = per_donor(R); D.to_csv(OUT / "zenodo16703438_per_donor.csv", index=False)
def summ(x): return pd.Series(dict(n_donors=len(x), gain_mean=x.gain.mean(), gain_sd=x.gain.std(ddof=1), donors_gain_positive=int((x.gain > 0).sum()), shuffled_mean=x.shuffled_gain.mean(), net_mean=x.net.mean(), net_donors_positive=int((x.net > 0).sum()),
    frac_a=x.frac_a_additive.mean(), frac_b=x.frac_b_squares.mean(), frac_c=x.frac_c_squares_pairs.mean(), frac_cshuf=x.frac_c_shuf.mean(), max_frac=x[["frac_a_additive", "frac_b_squares", "frac_c_squares_pairs", "frac_c_shuf"]].max().max()))
Dr = D[~D["null"]]; S = Dr.groupby(["control", "alpha", "gene_set", "scope"]).apply(summ).reset_index(); S.to_csv(OUT / "zenodo16703438_summary.csv", index=False)
SB = Dr.groupby(["control", "alpha", "gene_set", "scope", "braak"]).apply(summ).reset_index(); SB.to_csv(OUT / "zenodo16703438_summary_by_braak.csv", index=False)
# adoption rule for the within-donor design (per control, alpha, gene set): permuted-expression null
Dn = D[D["null"]]; ad = []
for (c, a, g, sc), x in Dn.groupby(["control", "alpha", "gene_set", "scope"]):
    ng = x.gain.mean(); mr = max(abs(x.r_a_additive.mean()), abs(x.r_b_squares.mean()), abs(x.r_c_squares_pairs.mean())); ad.append(dict(control=c, alpha=a, gene_set=g, scope=sc, null_gain_mean=ng, null_abs_r_max=mr, adopted=bool(ng <= 0.005 and mr < 0.02)))
AD = pd.DataFrame(ad); AD.to_csv(OUT / "zenodo16703438_null_adoption.csv", index=False)

# ---------------- pass / fail as written
P = Dr[(Dr.control == "lowfrac") & (Dr.alpha == 1.0) & (Dr.gene_set == "all366") & (Dr.scope == "lodo")].set_index("donor").loc[dons]
npos = int((P.gain > 0).sum()); netm = float(P.net.mean()); PASS = bool(npos >= 6 and netm > 0)
def md(df, cols, fmt="{:.4f}"):
    h = "| " + " | ".join(cols) + " |\n|" + "---|" * len(cols) + "\n"; return h + "\n".join("| " + " | ".join(fmt.format(v) if isinstance(v, (float, np.floating)) else str(v) for v in r) + " |" for r in df[cols].itertuples(index=False))
L = ["# RESULT: confirmatory test on Zenodo 16703438 (Xenium, 8 donors)\n"]
L.append(f"## {'PASS' if PASS else 'FAIL'} (as written in docs/PREREGISTRATION_CONFIRMATORY.md)\n")
L.append(f"Primary = all 366 genes, lowfrac, alpha 1.0, leave-one-donor-out. Gain after squares positive in **{npos} of 8** donors (needs >= 6); mean net (real minus shuffled-columns gain) = **{netm:+.4f}** (needs > 0). Rule: PASS if both, else FAIL. Mean gain {P.gain.mean():+.4f} (sd {P.gain.std(ddof=1):.4f}), mean shuffled gain {P.shuffled_gain.mean():+.4f}.\n")
L.append(f"Preregistration commit: {PREREG} (design file docs/PREREGISTRATION_CONFIRMATORY.md at that commit; one amendment, committed before any model run, in f448d0b). Ceiling: sherlock_spatial/models.py ceiling_bound = sqrt(2 rho/(1+rho)) (spatialkit-unify is not on origin/paper). Data: processed_xenium_slides.h5ad md5 8f96dcd7211d073e60998a4170c36a8e. Run once with the committed design; see the end of this file for any rerun note.\n")
pt = P.reset_index().copy(); pt = pt.merge(Dn[(Dn.control == "lowfrac") & (Dn.alpha == 1.0) & (Dn.gene_set == "all366") & (Dn.scope == "lodo")][["donor", "gain"]].rename(columns={"gain": "null_gain_permuted_expr"}), on="donor")
L.append("## Primary: per-donor LODO table (fractions of ceiling)\n"); L.append(md(pt, ["donor", "braak", "frac_a_additive", "frac_b_squares", "frac_c_squares_pairs", "frac_c_shuf", "gain", "shuffled_gain", "net", "null_gain_permuted_expr", "ceiling"])); L.append("")
sb = SB[(SB.control == "lowfrac") & (SB.alpha == 1.0) & (SB.gene_set == "all366") & (SB.scope == "lodo")]
L.append("## Primary by Braak stratum (LODO)\n"); L.append(md(sb, ["braak", "n_donors", "gain_mean", "donors_gain_positive", "shuffled_mean", "net_mean", "net_donors_positive", "frac_a", "frac_b", "frac_c"])); L.append("")
nm = Dn[(Dn.control == "lowfrac") & (Dn.alpha == 1.0) & (Dn.gene_set == "all366") & (Dn.scope == "lodo")]
L.append(f"Permuted-expression null, LODO (reported check): mean null gain after squares {nm.gain.mean():+.4f}; mean null r a/b/c = {nm.r_a_additive.mean():+.4f} / {nm.r_b_squares.mean():+.4f} / {nm.r_c_squares_pairs.mean():+.4f}.\n")
SP = S[(S.control == "lowfrac") & (S.alpha == 1.0) & (S.gene_set == "all366")]
L.append("## Fractions of ceiling, primary configuration, means over donors\n"); L.append(md(SP, ["scope", "frac_a", "frac_b", "frac_c", "frac_cshuf", "max_frac", "gain_mean", "donors_gain_positive", "shuffled_mean", "net_mean"]))
over = Dr[(Dr.control == "lowfrac") & (Dr.alpha == 1.0) & (Dr.gene_set == "all366")]; ov = over[(over[["frac_a_additive", "frac_b_squares", "frac_c_squares_pairs", "frac_c_shuf"]] > 1).any(axis=1)]
L.append(f"\nPer-donor fractions above 1 (primary configuration, any model, LODO or within): {len(ov)}" + ("" if ov.empty else "\n\n" + md(ov, ["scope", "donor", "frac_a_additive", "frac_b_squares", "frac_c_squares_pairs", "frac_c_shuf"])) + "\n")
L.append("## SECONDARY: within-donor (5 block folds, pooled ceiling), primary configuration, with the adoption rule\n")
wp = Dr[(Dr.control == "lowfrac") & (Dr.alpha == 1.0) & (Dr.gene_set == "all366") & (Dr.scope == "within")]; wn = Dn[(Dn.control == "lowfrac") & (Dn.alpha == 1.0) & (Dn.gene_set == "all366") & (Dn.scope == "within")].set_index("donor")[["gain"]].rename(columns={"gain": "null_gain"})
L.append(md(wp.set_index("donor").join(wn).reset_index(), ["donor", "braak", "frac_a_additive", "frac_b_squares", "frac_c_squares_pairs", "gain", "shuffled_gain", "net", "null_gain"])); a0 = AD[(AD.control == "lowfrac") & (AD.alpha == 1.0) & (AD.gene_set == "all366") & (AD.scope == "within")].iloc[0]
L.append(f"\nAdoption rule (null gain <= +0.005 and |null r| < 0.02): null gain {a0.null_gain_mean:+.4f}, max |null r| {a0.null_abs_r_max:.4f} -> within-donor design {'ADOPTED' if a0.adopted else 'NOT ADOPTED (within-donor numbers are not interpreted)'}.\n")
L.append("## SECONDARY: other configurations and gene sets (never enter pass/fail)\n"); L.append(md(S, ["control", "alpha", "gene_set", "scope", "n_donors", "gain_mean", "donors_gain_positive", "shuffled_mean", "net_mean", "net_donors_positive", "frac_a", "frac_b", "frac_c", "max_frac"])); L.append("\nNull adoption table (all configurations):\n"); L.append(md(AD, ["control", "alpha", "gene_set", "scope", "null_gain_mean", "null_abs_r_max", "adopted"]))
L.append("\n## Rerun note\nThe full script ran once and produced the real-data and null fits and the PASS result. Its summary step then showed a technical bug: the permuted-expression null was divided by a ceiling computed on the permuted data (about 0, so null fractions were meaningless, e.g. 0.93). Fixed in the summary step only (null r divided by the real-data ceiling of the same donor, fold and gene set, as in scripts/followup_f_within_design.py); a second invocation crashed on a donor dtype after reloading the CSVs and was fixed; the third invocation reused the saved fit CSVs. The real-data fit CSVs are byte-identical across invocations (checked with cmp for lowfrac a1.0); the PASS and every real-data number did not change. No design choice was changed.\n\nFiles: results/confirmatory/zenodo16703438_{raw,null}_*.csv, zenodo16703438_per_donor.csv, zenodo16703438_summary.csv, zenodo16703438_summary_by_braak.csv, zenodo16703438_null_adoption.csv.")
(OUT / "RESULT.md").write_text("\n".join(L) + "\n"); log("DONE " + ("PASS" if PASS else "FAIL")); print("\n".join(L[:6]))

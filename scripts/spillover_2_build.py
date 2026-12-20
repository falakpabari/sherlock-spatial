"""Spillover step 2 (whole SNU21 section, Baysor 0.9.0 correction): from Baysor's molecules.parquet build three F-suite inputs in the format of spatial_input_myeloid.h5ad
(SNU21 cells only): native_whole (native cells, native counts rebuilt from transcripts, qv >= 20), native_nuclear (same cells and labels, counts of transcripts with overlaps_nucleus == 1),
corrected (Baysor cells, with neighbor fractions and controls RECOMPUTED from the corrected cells).
Graph, neighbor composition, pair labels and controls follow scripts/02_build_input.py exactly (Delaunay-50, annotated neighbors only, THR 0.10, lowfrac and avgcomp 10 percent quantile per
patient x af x celltype stratum with >= 20 cells), using the repo's spatialkit. The set of supported pair labels is the one of the full 4-patient input (a single section cannot re-derive the
'>= 200 cells in >= 3 patients' rule), read from the stored input.
Label transfer (as in the pilot, scripts/step6_pilot_2_counts.py): a Baysor cell takes the native cell holding most of its transcripts (majority native cell); every Baysor cell inherits that cell's authors' label
(celltype, major, af) for the neighbor composition; a corrected cell is a focal (myeloid) cell only if it is the mutual best match of a native myeloid/microglia cell (one-to-one pairing).
Native cells = annotated cells of the authors' table (sample EGFR-4) present in cell_feature_matrix.h5, as in scripts/01_prepare_sections.py (graph nodes; qc_filter false).
Usage: python scripts/spillover_2_build.py --sec-dir SNU21 --transcripts transcripts.parquet --seg-dir seg_full --labels xenium_4samples_meta.data.csv --af-bins SNU21_AF.csv --stored-input spatial_input_myeloid.h5ad --out DIR"""
import argparse, json, time, sys, importlib.util
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad, h5py, pyarrow.parquet as pq
HERE = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(HERE))
from spatialkit.graphs import build_graph
from spatialkit.composition import neighbor_composition
ap = argparse.ArgumentParser(); [ap.add_argument(f"--{k}") for k in ("sec-dir", "transcripts", "seg-dir", "labels", "af-bins", "stored-input", "out")]; a = ap.parse_args(); T0 = time.time()
OUT = Path(a.out); OUT.mkdir(parents=True, exist_ok=True); MY = {"myeloid", "microglia"}; SAMPLE = "EGFR-4"
def log(*s): print(f"[{time.time()-T0:.0f}s]", *s, flush=True)
spec = importlib.util.spec_from_file_location("prep01", HERE / "scripts/01_prepare_sections.py"); prep01 = importlib.util.module_from_spec(spec); spec.loader.exec_module(prep01)

# ---------------- stored input (gene order, types, supported labels, reference SNU21 rows)
S = ad.read_h5ad(a.stored_input); genes = list(S.var_names); gi = {g: i for i, g in enumerate(genes)}; ng = len(genes); types = list(S.uns["neighbor_types"])
Ssn = S[(S.obs.section == "SNU21").values]; supported = set(S.obs.loc[S.obs.label_supported, "pair_label"].unique())
log("stored input SNU21 cells", Ssn.n_obs, "supported labels", len(supported))

# ---------------- native table (as 01_prepare_sections.py, SNU21)
cells = pd.read_csv(Path(a.sec_dir) / "cells.csv.gz"); ncell_tab = len(cells)
with h5py.File(Path(a.sec_dir) / "cell_feature_matrix.h5", "r") as f: bc = np.array([x.decode() if isinstance(x, bytes) else x for x in f["matrix/barcodes"][:]])
lab = pd.read_csv(a.labels, low_memory=False); Ls = lab[lab["sample"] == SAMPLE]; Lm = Ls.set_index("bc"); L3 = Lm[["celltype", "major", "combine"]]
ann = pd.Index(bc).isin(L3.index); node_ids = bc[ann]; log(f"h5 cells {len(bc)}, label-table cells (EGFR-4) {len(Ls)}, annotated nodes {len(node_ids)}")
ct = cells.set_index("cell_id").loc[node_ids]; row_of = pd.Index(cells.cell_id).get_indexer(node_ids)
nat = pd.DataFrame({"celltype": L3.loc[node_ids, "celltype"].fillna("unlabeled").values, "major": L3.loc[node_ids, "major"].fillna("unlabeled").values,
                    "x": ct.x_centroid.values, "y": ct.y_centroid.values}, index=node_ids)
mm = Lm.loc[node_ids]; bins = prep01.load_bins(a.af_bins); nat["af"] = pd.Series(prep01.af_lookup(bins, ((mm.x1 + mm.x2) / 2).values, ((mm.y1 + mm.y2) / 2).values), index=node_ids).fillna("NA").astype(str).values
nat["focal"] = nat.major.isin(MY).values; row2node = np.full(ncell_tab, -1); row2node[row_of] = np.arange(len(node_ids))
log("native nodes", len(nat), "myeloid", int(nat.focal.sum()), "af coverage", float((nat.af != "NA").mean()))

# ---------------- transcripts (qv >= 20) and Baysor molecules, same row order
def rd(path, cols, cat):
    tb = pq.read_table(path, columns=cols, read_dictionary=[c for c in cat if c in cols]).unify_dictionaries(); out = {}
    for c in cols:
        ch = tb[c].combine_chunks()
        out[c] = (ch.indices.to_numpy(zero_copy_only=False), np.array(ch.dictionary.to_pylist(), dtype=object)) if c in cat else ch.to_numpy(zero_copy_only=False)
    return out
t = rd(a.transcripts, ["feature_name", "overlaps_nucleus", "qv", "prior", "x_location", "y_location"], {"feature_name"}); q = t["qv"] >= 20
gcode, gdict = t["feature_name"]; gmap = np.array([gi.get(g, -1) for g in gdict]); g_t = gmap[gcode][q]; assert (g_t >= 0).all()
prior = t["prior"][q].astype(np.int64); nuc = t["overlaps_nucleus"][q] == 1; x = t["x_location"][q].astype(np.float64); y = t["y_location"][q].astype(np.float64); n_tx = len(g_t); del t
mfile = Path(a.seg_dir) / "molecules.parquet"; cols_m = pq.read_schema(mfile).names; log("molecules columns", cols_m)
m = rd(mfile, ["gene", "cell"], {"gene", "cell"}); mg = np.array([gi.get(g, -1) for g in m["gene"][1]])[m["gene"][0]]
assert len(mg) == n_tx and (mg == g_t).all(), "molecules.parquet row order differs from the input after the qv filter"
if "x" in cols_m: mx = pq.read_table(mfile, columns=["x"])["x"].to_numpy(); assert np.allclose(mx, x, atol=1e-2), "x differs"
ccode, cdict = m["cell"]; zero = [i for i, v in enumerate(cdict) if str(v) in ("0", "0.0")]; assigned = ~np.isin(ccode, zero); del m
bcodes, buniq = pd.factorize(ccode[assigned]); nb = len(buniq); log("transcripts qv20", n_tx, "baysor cells", nb, "unassigned", int((~assigned).sum()))
bidx = np.full(n_tx, -1); bidx[assigned] = bcodes

# ---------------- counts
def csr(rows, cols, nr): return sp.csr_matrix((np.ones(len(rows), np.float32), (rows, cols)), shape=(nr, ng))
nrow = prior - 1; nnode = np.where(prior > 0, row2node[np.maximum(nrow, 0)], -1); inn = nnode >= 0
N = csr(nnode[inn], g_t[inn], len(nat)); NN = csr(nnode[inn & nuc], g_t[inn & nuc], len(nat)); B = csr(bidx[assigned], g_t[assigned], nb)
bx = np.bincount(bidx[assigned], weights=x[assigned], minlength=nb) / np.maximum(np.bincount(bidx[assigned], minlength=nb), 1); by = np.bincount(bidx[assigned], weights=y[assigned], minlength=nb) / np.maximum(np.bincount(bidx[assigned], minlength=nb), 1)
tot_b = np.bincount(bidx[assigned], minlength=nb)
# check native rebuilt counts vs h5 matrix and vs stored input
with h5py.File(Path(a.sec_dir) / "cell_feature_matrix.h5", "r") as f:
    mt = f["matrix"]; Xh = sp.csc_matrix((mt["data"][:], mt["indices"][:], mt["indptr"][:]), shape=tuple(mt["shape"][:])).T.tocsr()   # cells x features
    fnames = np.array([v.decode() if isinstance(v, bytes) else v for v in mt["features/name"][:]]); ftype = np.array([v.decode() if isinstance(v, bytes) else v for v in mt["features/feature_type"][:]])
fsel = [np.where((fnames == g) & (ftype == "Gene Expression"))[0][0] for g in genes]; Xh = Xh[:, fsel]; Xh = Xh[pd.Index(bc).get_indexer(node_ids)]
eq_h5 = float(1 - (N != Xh).nnz / (N.shape[0] * ng)); rows_equal_h5 = float((np.asarray((N != Xh).sum(1)).ravel() == 0).mean())
log(f"native counts rebuilt from transcripts vs cell_feature_matrix.h5: entries equal {eq_h5:.6f}, cells identical {rows_equal_h5:.4f}")

# ---------------- build_input as scripts/02_build_input.py (one section)
non_my = [tp for tp in types if tp not in MY]; tix = {tp: i for i, tp in enumerate(types)}; nm_idx = [tix[tp] for tp in non_my]; THR = 0.10; QQ = 0.10; MIN_STRATUM = 20
def pair_label(r):
    pres = sorted([(r[i], non_my[i]) for i in range(len(non_my)) if r[i] >= THR], key=lambda z: -z[0])
    return "none" if not pres else pres[0][1] if len(pres) == 1 else "+".join(sorted([pres[0][1], pres[1][1]]))
def build_input(tab, X, desc):
    xy = tab[["x", "y"]].values; labi = np.array([tix.get(str(v), -1) for v in tab.major]); A, _ = build_graph(xy, "delaunay_50")
    my = np.where(tab.focal.values)[0]; F, deg = neighbor_composition(A, labi, len(types), cells=my, mode="exclude"); keep = deg > 0; my = my[keep]; F = F[keep]
    d = tab.iloc[my][["celltype", "major", "af"]].copy(); d["patient"] = "SNU21"; d["section"] = "SNU21"; d["deg"] = deg[keep]; d["x"] = xy[my, 0]; d["y"] = xy[my, 1]; d["cell_id"] = tab.index[my].values; d.index = [f"SNU21:{c}" for c in d.cell_id]
    Fn = F[:, nm_idx]; d["nonmy_frac"] = Fn.sum(1); d["pair_label"] = [pair_label(r) for r in Fn]; d["label_supported"] = d.pair_label.isin(supported)
    fcols = [f"f_{tp}" for tp in non_my]
    for j, tp in enumerate(non_my): d[f"f_{tp}"] = Fn[:, j]
    d["dist_avg"] = np.abs(d[fcols].values - d[fcols].values.mean(0)).sum(1); d["stratum"] = d.patient + "|" + d.af + "|" + d.celltype
    def qf(g, col): return (g[col] <= np.quantile(g[col], QQ)) if len(g) >= MIN_STRATUM else pd.Series(False, index=g.index)
    for name, col in (("lowfrac", "nonmy_frac"), ("avgcomp", "dist_avg")):
        d[f"ctrl_{name}"] = d.groupby("stratum", group_keys=False).apply(lambda g, c=col: qf(g, c)).reindex(d.index).values
        d[f"pert_{name}"] = np.where(d[f"ctrl_{name}"], "NTC", np.where(d.label_supported, d.pair_label, "drop"))
    d = d.drop(columns=["stratum"]); Xs = X[my].tocsr()
    out = ad.AnnData(X=Xs, obs=d.drop(columns=["cell_id"]).copy(), var=pd.DataFrame(index=genes)); out.obs["cell_id"] = d.cell_id.values
    out.obsm["spatial"] = d[["x", "y"]].values; out.obsm["neighbor_fractions"] = F; out.uns["neighbor_types"] = np.array(types); out.uns["description"] = desc
    return out, my, A

# native whole and nuclear
nat_in, my_nat, _ = build_input(nat, N, "SNU21 native whole-cell counts rebuilt from transcripts (qv>=20), native graph and labels")
nat_nuc = nat_in.copy(); nat_nuc.X = NN[my_nat].tocsr(); nat_nuc.uns = dict(nat_nuc.uns); nat_nuc.uns["description"] = "SNU21 nucleus-only counts (overlaps_nucleus == 1) of the same native cells, native graph and labels"
# sanity vs stored input
ref = Ssn.obs.copy(); ref.index = ref.cell_id.astype(str).values; mine = nat_in.obs.copy(); mine.index = mine.cell_id.astype(str).values
common = ref.index.intersection(mine.index); san = dict(stored_cells=len(ref), rebuilt_cells=len(mine), common=len(common), only_stored=int(len(ref) - len(common)), only_rebuilt=int(len(mine) - len(common)))
r, mi = ref.loc[common], mine.loc[common]; ia = pd.Index(nat_in.obs.cell_id.astype(str)).get_indexer(common); ib = pd.Index(Ssn.obs.cell_id.astype(str)).get_indexer(common)
san["max_abs_diff_neighbor_fractions"] = float(np.abs(nat_in.obsm["neighbor_fractions"][ia] - Ssn.obsm["neighbor_fractions"][ib]).max()); san["pert_lowfrac_equal"] = float((r.pert_lowfrac.values == mi.pert_lowfrac.values).mean()); san["pert_avgcomp_equal"] = float((r.pert_avgcomp.values == mi.pert_avgcomp.values).mean())
Xs_ = Ssn.X[ib]; Xs_ = Xs_.toarray() if hasattr(Xs_, "toarray") else np.asarray(Xs_); Xm_ = nat_in.X[ia].toarray(); san["counts_equal_stored_input_entries"] = float((Xs_ == Xm_).mean()); san["counts_cells_identical"] = float((Xs_ == Xm_).all(1).mean())
san["counts_equal_h5_entries"] = eq_h5; san["counts_cells_identical_h5"] = rows_equal_h5; san["same_cell_order_as_stored"] = bool((nat_in.obs.cell_id.values == Ssn.obs.cell_id.values).all()) if len(ref) == len(mine) else False
log("sanity", san)
# put the native inputs in the stored order when the cell sets agree (so the F suite sees identical row order)
if san["only_stored"] == 0 and san["only_rebuilt"] == 0 and not san["same_cell_order_as_stored"]:
    o = pd.Index(nat_in.obs.cell_id.astype(str)).get_indexer(Ssn.obs.cell_id.astype(str)); nat_in = nat_in[o].copy(); nat_nuc = nat_nuc[o].copy(); log("native inputs reordered to the stored order")
nat_in.write_h5ad(OUT / "input_native_whole.h5ad", compression="gzip"); nat_nuc.write_h5ad(OUT / "input_native_nuclear.h5ad", compression="gzip")

# ---------------- label transfer and corrected input
C = sp.csr_matrix((np.ones((assigned & (prior > 0)).sum(), np.float32), (bidx[assigned & (prior > 0)], nrow[assigned & (prior > 0)])), shape=(nb, ncell_tab))
Cs_row = np.asarray(C.sum(1)).ravel(); maj_row = np.asarray(C.argmax(1)).ravel(); maj_cnt = np.asarray(C.max(1).todense()).ravel(); maj_row = np.where(Cs_row > 0, maj_row, -1); share = maj_cnt / np.maximum(tot_b, 1)
Cc = C.tocsc(); best_b = np.asarray(Cc.argmax(0)).ravel(); col_sum = np.asarray(Cc.sum(0)).ravel(); mutual = (col_sum > 0) & (maj_row[best_b] == np.arange(ncell_tab))   # native cell row r is paired with Baysor cell best_b[r]
node_of_b = np.where(maj_row >= 0, row2node[np.maximum(maj_row, 0)], -1)
paired_b = np.full(nb, -1); nodes_rows = row_of[nat.focal.values]; pm = mutual[nodes_rows]; paired_b[best_b[nodes_rows[pm]]] = nodes_rows[pm]
corr = pd.DataFrame({"celltype": np.where(node_of_b >= 0, nat.celltype.values[np.maximum(node_of_b, 0)], "unlabeled"), "major": np.where(node_of_b >= 0, nat.major.values[np.maximum(node_of_b, 0)], "unlabeled"),
                     "af": np.where(node_of_b >= 0, nat.af.values[np.maximum(node_of_b, 0)], "NA"), "x": bx, "y": by, "focal": paired_b >= 0}, index=[f"b{u}" for u in range(nb)])
cor_in, my_cor, _ = build_input(corr, B, "SNU21 Baysor-corrected counts; neighbor fractions and controls recomputed from the corrected cells (Delaunay-50 on Baysor centroids); labels transferred by majority native cell")
cor_in.obs["native_partner"] = cells.cell_id.values[paired_b[my_cor]]; assert (paired_b[my_cor] >= 0).all(); cor_in.obs["partner_nuclear_total"] = np.asarray(NN[row2node[paired_b[my_cor]]].sum(1)).ravel()
cor_in.write_h5ad(OUT / "input_corrected.h5ad", compression="gzip")

# ---------------- label transfer statistics
nm_ = nat.focal.values; n_my = int(nm_.sum()); n_pair = int((paired_b >= 0).sum())
def mut_rate(mask):
    r_ = row_of[mask]; return float(mutual[r_].mean()) if len(r_) else float("nan")
by_type = pd.DataFrame([dict(major=mj, native_cells=int((nat.major == mj).sum()), mutual_best_rate=mut_rate((nat.major == mj).values)) for mj in sorted(nat.major.unique())])
by_type.to_csv(OUT / "label_transfer_by_type.csv", index=False)
cb = pd.Series(corr.major).value_counts().rename_axis("major").reset_index(name="corrected_cells"); cb = cb.merge(by_type[["major", "native_cells"]], on="major", how="outer"); cb.to_csv(OUT / "corrected_vs_native_counts_by_type.csv", index=False)
lt = dict(native_nodes=len(nat), native_myeloid=n_my, native_myeloid_in_stored_input_graph=int(nat_in.n_obs), baysor_cells=int(nb), baysor_cells_with_any_native_prior=int((maj_row >= 0).sum()),
          baysor_cells_majority_native_annotated=int((node_of_b >= 0).sum()), baysor_cells_majority_native_annotated_frac=float((node_of_b >= 0).mean()), baysor_cells_majority_share_ge_half=float((share >= 0.5).mean()), baysor_median_majority_share=float(np.median(share)),
          native_myeloid_with_corrected_partner=n_pair, native_myeloid_pairing_rate=float(n_pair / n_my), corrected_cells_focal=n_pair, corrected_cells_focal_frac_of_baysor=float(n_pair / nb),
          corrected_focal_cells_in_input_with_annotated_neighbor=int(cor_in.n_obs), native_myeloid_in_input=int(nat_in.n_obs),
          median_tx_native_myeloid=float(np.median(np.asarray(N[row2node[row_of[nm_]]].sum(1)))) if False else float(np.median(np.asarray(N[np.where(nm_)[0]].sum(1)))),
          median_tx_nuclear_myeloid=float(np.median(np.asarray(NN[np.where(nm_)[0]].sum(1)))), median_tx_corrected_focal=float(np.median(np.asarray(B[np.where(paired_b >= 0)[0]].sum(1)))),
          median_tx_native_all=float(np.median(np.asarray(N.sum(1)))), median_tx_corrected_all=float(np.median(np.asarray(B.sum(1)))),
          transcripts_qv20=int(n_tx), transcripts_unassigned_by_baysor=int((~assigned).sum()), sanity=san)
# purity: share of a focal corrected cell's transcripts that sit in its paired native cell
pb = np.where(paired_b >= 0)[0]; lt["focal_pair_median_share_of_corrected_tx_in_native"] = float(np.median(share[pb])); lt["focal_pair_median_share_of_native_tx_in_corrected"] = float(np.median(maj_cnt[pb] / np.maximum(np.asarray(N[row2node[paired_b[pb]]].sum(1)).ravel(), 1)))
json.dump(lt, open(OUT / "label_transfer.json", "w"), indent=1, default=str); log(json.dumps(lt, indent=1, default=str)); log("DONE")

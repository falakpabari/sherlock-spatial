"""Step 6 pilot (crop of SNU21, 19,999 native cells, pilot, not comparable to the SNU21 tables).
Stage 2: from Baysor's molecules.parquet (same row order as the crop parquet after the qv >= 20 filter) build cell x gene counts for three versions of every native myeloid cell
of the crop that has a one-to-one corrected counterpart: native whole-cell, native nucleus-only (overlaps_nucleus == 1), Baysor-corrected.
Label transfer rule: a Baysor cell takes the native cell that holds most of its transcripts (majority native cell, prior code); a native myeloid cell is paired with the Baysor cell that holds most
of ITS transcripts; the pair is kept only if each is the other's best match (mutual best, one-to-one). The corrected cell then carries the native cell's label and neighbor fractions.
Usage: python scripts/step6_pilot_2_counts.py --crop-transcripts P --seg-dir D --input spatial_input_myeloid.h5ad --out-matrices DIR --out-tables DIR"""
import argparse, json, time
T0 = time.time()
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad
ap = argparse.ArgumentParser(); ap.add_argument("--crop-transcripts"); ap.add_argument("--crop-cells"); ap.add_argument("--seg-dir"); ap.add_argument("--input"); ap.add_argument("--out-matrices"); ap.add_argument("--out-tables"); a = ap.parse_args()
A = ad.read_h5ad(a.input); genes = list(A.var_names); gi = {g: i for i, g in enumerate(genes)}; ng = len(genes)
obs = A.obs[A.obs.section == "SNU21"]
cc = pd.read_csv(a.crop_cells); crop_ids = list(cc.cell_id); nid = {c: i for i, c in enumerate(crop_ids)}   # prior code = index + 1
t = pd.read_parquet(a.crop_transcripts, columns=["cell_id", "feature_name", "overlaps_nucleus", "qv", "prior"]); t = t[t.qv >= 20].reset_index(drop=True)
m = pd.read_parquet(f"{a.seg_dir}/molecules.parquet", columns=["cell", "gene"]); assert len(t) == len(m) and (t.feature_name.values == m.gene.values).all()
g = t.feature_name.map(gi).values; b_names = m.cell.values; assigned = b_names != "0"
bc = pd.Series(b_names[assigned]); bcodes, buniq = pd.factorize(bc); nb = len(buniq)
prior = t.prior.values[assigned] - 1; has_prior = prior >= 0
print("loaded", time.time() - T0, flush=True)
# contingency Baysor cell x native cell (native = crop cell with a prior code)
C = sp.csr_matrix((np.ones(has_prior.sum()), (bcodes[has_prior], prior[has_prior])), shape=(nb, len(crop_ids)))
maj_n = np.asarray(C.argmax(1)).ravel(); maj_share = np.asarray(C.max(1).todense()).ravel() / np.maximum(np.asarray(C.sum(1)).ravel(), 1); tot_b = np.bincount(bcodes, minlength=nb)
best_b = np.asarray(C.tocsc().argmax(0)).ravel()
print("contingency", time.time() - T0, flush=True)
# counts per Baysor cell and per native cell (all / nuclear), genes in the input var order
B = sp.csr_matrix((np.ones(assigned.sum()), (bcodes, g[assigned])), shape=(nb, ng))
nc_all = t.cell_id.map(nid).values; inc = ~np.isnan(nc_all)
N = sp.csr_matrix((np.ones(inc.sum()), (nc_all[inc].astype(int), g[inc])), shape=(len(crop_ids), ng))
nuc = inc & (t.overlaps_nucleus.values == 1); NN = sp.csr_matrix((np.ones(nuc.sum()), (nc_all[nuc].astype(int), g[nuc])), shape=(len(crop_ids), ng))
print("counts", time.time() - T0, flush=True)
# native myeloid cells of the crop (labels exist only for these in the processed input)
my = obs[obs.cell_id.isin(nid)]; my_n = my.cell_id.map(nid).values.astype(int)
Cs = np.asarray(C.sum(1)).ravel(); ok = (Cs[best_b[my_n]] > 0) & (maj_n[best_b[my_n]] == my_n)   # mutual best match
pair = list(zip(my_n[ok], best_b[my_n[ok]]))
pn = np.array([p[0] for p in pair]); pb = np.array([p[1] for p in pair])
keep = my.set_index(my.cell_id.map(nid).values).loc[pn]
print("pairs", time.time() - T0, flush=True)
# sanity: our native whole-cell counts vs the processed input X
X0 = A.X[np.where(obs.cell_id.isin(nid).values)[0] if False else A.obs.index.get_indexer(my.index)]; X0 = X0.toarray() if hasattr(X0, "toarray") else np.asarray(X0)
same = float((np.asarray(N[my_n].todense()) == X0).mean())
out = a.out_matrices
sp.save_npz(f"{out}/native_whole.npz", N[pn].tocsr()); sp.save_npz(f"{out}/native_nuclear.npz", NN[pn].tocsr()); sp.save_npz(f"{out}/corrected.npz", B[pb].tocsr())
pd.Series(keep.cell_id.values).to_csv(f"{out}/paired_native_cell_ids.csv", index=False, header=["cell_id"]); pd.Series(buniq[pb]).to_csv(f"{out}/paired_baysor_cells.csv", index=False, header=["baysor_cell"])
# per-gene sanity and summary
sh = np.asarray(C[pb, pn]).ravel()
S = dict(pilot="pilot, 19,999-cell centred square crop of SNU21, not comparable to the SNU21 tables", native_cells_in_crop=len(crop_ids), native_myeloid_cells_in_crop=int(len(my)), baysor_cells=int(nb),
         baysor_cells_with_native_majority=int((maj_n >= 0).sum()), baysor_cells_majority_share_ge_half=float((maj_share >= 0.5).mean()), baysor_median_majority_share=float(np.median(maj_share)),
         mutual_best_pairs_myeloid=int(len(pn)), label_transfer_rate_of_native_myeloid=float(len(pn) / len(my)),
         corrected_cells_labelled_myeloid=int(len(pb)), corrected_cells_total=int(nb), corrected_labelled_fraction=float(len(pb) / nb),
         native_counts_equal_processed_input_X=same, median_transcripts_native=float(np.median(np.asarray(N[pn].sum(1)))), median_transcripts_nuclear=float(np.median(np.asarray(NN[pn].sum(1)))), median_transcripts_corrected=float(np.median(np.asarray(B[pb].sum(1)))),
         median_shared_transcripts_in_pair=float(np.median(sh)), transcripts_unassigned_by_baysor=int((~assigned).sum()), transcripts_total_qv20=int(len(t)))
json.dump(S, open(f"{a.out_tables}/counts_summary.json", "w"), indent=1); print(json.dumps(S, indent=1))

"""Depth matching for the Baysor comparison. Whole-cell counts of each native focal cell are thinned to that cell's NUCLEAR total (multivariate hypergeometric, rng seed 0, cells in input order; as scripts/06_nuclear.py).
Corrected counts of each paired focal cell are thinned to the nuclear total of its native partner (obs native_partner; capped at the corrected cell's own total). Writes input_thin_whole.h5ad and input_thin_corrected.h5ad; the nucleus-only row is the existing input_native_nuclear.h5ad.
Usage: python scripts/spillover_6_thin.py --dir inputs"""
import argparse, json, numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad
ap = argparse.ArgumentParser(); ap.add_argument("--dir"); a = ap.parse_args(); D = a.dir
W = ad.read_h5ad(f"{D}/input_native_whole.h5ad"); N = ad.read_h5ad(f"{D}/input_native_nuclear.h5ad"); C = ad.read_h5ad(f"{D}/input_corrected.h5ad"); assert (W.obs.cell_id.values == N.obs.cell_id.values).all()
nuc_tot = np.asarray(N.X.sum(1)).ravel().astype(np.int64); rng = np.random.default_rng(0)
def thin(X, k, rng):
    X = sp.csr_matrix(X); rows = []; capped = 0
    for i in range(X.shape[0]):
        a_ = np.asarray(X[i].todense()).ravel().astype(np.int64); kk = int(min(k[i], a_.sum())); capped += int(k[i] > a_.sum()); rows.append(rng.multivariate_hypergeometric(a_, kk) if kk > 0 else np.zeros_like(a_))
    return sp.csr_matrix(np.stack(rows).astype(np.float32)), capped
Wt, cap_w = thin(W.X, nuc_tot, rng); W2 = W.copy(); W2.X = Wt; W2.uns = dict(W2.uns); W2.uns["description"] = "whole-cell counts thinned to each cell's nuclear total (seed 0)"; W2.write_h5ad(f"{D}/input_thin_whole.h5ad", compression="gzip")
kc = C.obs.partner_nuclear_total.values
Ct, cap_c = thin(C.X, kc.astype(np.int64), np.random.default_rng(0)); C2 = C.copy(); C2.X = Ct; C2.uns = dict(C2.uns); C2.uns["description"] = "corrected counts thinned to the nuclear total of the native partner (seed 0)"; C2.write_h5ad(f"{D}/input_thin_corrected.h5ad", compression="gzip")
med = lambda X: float(np.median(np.asarray(sp.csr_matrix(X).sum(1)).ravel()))
out = dict(median_tx_native_whole_full=med(W.X), median_tx_thin_whole=med(Wt), median_tx_nuclear=med(N.X), median_tx_corrected_full=med(C.X), median_tx_thin_corrected=med(Ct), cells_native=W.n_obs, cells_corrected=C.n_obs,
           cells_with_zero_nuclear=int((nuc_tot == 0).sum()), corrected_cells_capped=cap_c, native_capped=cap_w, corrected_cells_zero_target=int((kc == 0).sum()))
json.dump(out, open(f"{D}/thin_summary.json", "w"), indent=1); print(out)

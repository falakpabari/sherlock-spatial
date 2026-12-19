"""Followup split-half ceiling (does not replace sherlock_spatial.models.ceilings, which the committed results use).
Same estimator (random cell halves, label-minus-NTC effects, contrast r and pooled r, Spearman-Brown) with the two fixes the owner specified as parameters:
  n_half   : number of random half-splits (committed code: 20; followup default 50, never below 20)
  min_cells: labels with fewer held-out cells are dropped BEFORE both the ceiling and the model score, so both use the same held-out cells and labels
             (committed code: 30; followup default 200)
The same label set must be used for the model effects (use keep_labels below for both). Optional sqrt output: the Spearman-Brown value is the reliability r_xx of the
full-sample observed contrast; the largest correlation a perfect predictor can reach with that noisy contrast is sqrt(r_xx) (reported as *_sqrt, not used by default)."""
import numpy as np
from sherlock_spatial.models import effects, flat_r, cen

def keep_labels(labh, min_cells=200, ntc="NTC"):
    """Labels (excluding NTC) with at least min_cells held-out cells; NTC must be present."""
    import pandas as pd
    nh = pd.Series(labh).value_counts(); return [l for l in nh.index if l != ntc and nh[l] >= min_cells] if ntc in nh.index else []

def ceilings_fixed(Yh, labh, labels, rng, gsel, n_half=50):
    """Drop-in for models.ceilings with n_half >= 20 halves. Returns {gene_set: (contrast, pooled)} Spearman-Brown values."""
    assert n_half >= 20
    rp = {g: [] for g in gsel}; rc = {g: [] for g in gsel}
    for _ in range(n_half):
        half = rng.random(len(labh)) < 0.5; E1 = effects(Yh[half], labh[half], labels); E2 = effects(Yh[~half], labh[~half], labels)
        for g, m in gsel.items(): rp[g].append(flat_r(E1[:, m], E2[:, m])); rc[g].append(flat_r(cen(E1[:, m]), cen(E2[:, m])))
    sb = lambda v: 2 * np.nanmean(v) / (1 + np.nanmean(v)); return {g: (sb(rc[g]), sb(rp[g])) for g in gsel}

def ceiling_int(Yh, lh, nl, rng, gsets, n_half=50):
    """Same estimator for integer labels 0..nl-1 with NTC = nl (the 08_seaad layout). Returns {gene_set: (reliability_contrast, sqrt_of_it)}."""
    import scipy.sparse as sp
    def eff(Y, l):
        O = sp.csr_matrix((np.ones(len(l)), (np.arange(len(l)), l)), shape=(len(l), nl + 1)); M = np.asarray(O.T @ Y) / np.maximum(np.asarray(O.sum(0)).ravel(), 1)[:, None]; return M[:nl] - M[nl]
    rc = {g: [] for g in gsets}
    for _ in range(n_half):
        half = rng.random(len(lh)) < 0.5; E1 = eff(Yh[half], lh[half]); E2 = eff(Yh[~half], lh[~half])
        for g, m in gsets.items(): rc[g].append(flat_r(cen(E1[:, m]), cen(E2[:, m])))
    out = {}
    for g, v in rc.items(): m = np.nanmean(v); s = 2 * m / (1 + m); out[g] = (s, float(np.sqrt(max(s, 0))))
    return out

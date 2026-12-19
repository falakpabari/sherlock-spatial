"""Followup split-half ceiling helpers (thin wrappers over sherlock_spatial.models, which now holds the single ceiling function).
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
    """Kept for the followup scripts: now identical to models.ceilings (matched bound sqrt(2 rho / (1 + rho)))."""
    assert n_half >= 20
    from sherlock_spatial.models import ceilings
    return ceilings(Yh, labh, labels, rng, gsel, n_half)

def ceiling_int(Yh, lh, nl, rng, gsets, n_half=50):
    """Integer labels 0..nl-1 with NTC = nl (the 08_seaad layout). Returns {gene_set: (reliability_contrast, ceiling_bound)}; the SCORE ceiling is element [1] (= sqrt of the Spearman-Brown reliability)."""
    from sherlock_spatial.models import half_rho, reliability, ceiling_bound
    return {g: (reliability(rc), ceiling_bound(rc)) for g, (rc, rp) in half_rho(Yh, lh, nl, rng, gsets, n_half).items()}

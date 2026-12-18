"""Ridge suite (additive, +squares, +squares+pairwise products) and the contrast-r score with its split-half ceiling."""
import numpy as np

def products(F): n = F.shape[1]; return np.stack([F[:, i] * F[:, j] for i in range(n) for j in range(i + 1, n)], 1)
def design(F, name): return F if name == "a_additive" else np.c_[F, F ** 2] if name == "b_squares" else np.c_[F, F ** 2, products(F)]
def effects(Y, lab, labels):  # rows = labels, cols = genes: mean of label cells minus mean of NTC cells
    c = Y[lab == "NTC"].mean(0); return np.stack([Y[lab == l].mean(0) - c for l in labels])
def flat_r(a, b): a = a.ravel(); b = b.ravel(); ok = np.isfinite(a) & np.isfinite(b); return float(np.corrcoef(a[ok], b[ok])[0, 1]) if a[ok].std() > 1e-12 and b[ok].std() > 1e-12 else float("nan")
def cen(E): return E - E.mean(0, keepdims=True)
def ceilings(Yh, labh, labels, rng, gsel, n=20):  # split-half + Spearman-Brown, pooled and contrast, for each gene set (same halves for all)
    rp = {g: [] for g in gsel}; rc = {g: [] for g in gsel}
    for _ in range(n):
        half = rng.random(len(labh)) < 0.5; E1 = effects(Yh[half], labh[half], labels); E2 = effects(Yh[~half], labh[~half], labels)
        for g, m in gsel.items(): rp[g].append(flat_r(E1[:, m], E2[:, m])); rc[g].append(flat_r(cen(E1[:, m]), cen(E2[:, m])))
    sb = lambda v: 2 * np.mean(v) / (1 + np.mean(v)); return {g: (sb(rc[g]), sb(rp[g])) for g in gsel}

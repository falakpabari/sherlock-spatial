"""Ridge suite (additive, +squares, +squares+pairwise products) and the contrast-r score with its noise ceiling.
The ceiling is ONE function, ceiling_bound(rho) = sqrt(2 rho / (1 + rho)), rho = split-half correlation of the label effects. 2 rho / (1 + rho) is the Spearman-Brown reliability of the
full-sample observed contrast; the score is a correlation r with the (unobserved) truth, whose matching upper bound is the square root of that reliability. Every script scores r / ceiling_bound.
Within-donor scores: out-of-fold predictions of the 5 block folds are stitched per donor (cells held in several folds: predictions averaged, never-held cells excluded) and r and the
ceiling are computed on those same pooled cells and labels (>= MIN_POOL cells per label, N_HALF random half-splits)."""
import numpy as np, pandas as pd, scipy.sparse as sp
N_HALF, MIN_POOL, MIN_FOLD = 50, 200, 30

def reliability(rho): rho = float(rho); return 2 * rho / (1 + rho) if rho > 0 else float("nan")   # Spearman-Brown, full-sample reliability of the observed contrast
def ceiling_bound(rho): s = reliability(rho); return float(np.sqrt(s)) if s == s else float("nan")   # THE ceiling: largest correlation with the truth that a perfect predictor can reach

def products(F): n = F.shape[1]; return np.stack([F[:, i] * F[:, j] for i in range(n) for j in range(i + 1, n)], 1)
def design(F, name): return F if name == "a_additive" else np.c_[F, F ** 2] if name == "b_squares" else np.c_[F, F ** 2, products(F)]
def bound_from_reliability(sb): return float(np.sqrt(sb)) if sb == sb and sb > 0 else float("nan")   # re-score a stored Spearman-Brown value (e.g. from a SHERLOCK run) with the matched bound
def effects(Y, lab, labels):  # rows = labels, cols = genes: mean of label cells minus mean of NTC cells
    c = Y[lab == "NTC"].mean(0); return np.stack([Y[lab == l].mean(0) - c for l in labels])
def flat_r(a, b): a = a.ravel(); b = b.ravel(); ok = np.isfinite(a) & np.isfinite(b); return float(np.corrcoef(a[ok], b[ok])[0, 1]) if a[ok].std() > 1e-12 and b[ok].std() > 1e-12 else float("nan")
def cen(E): return E - E.mean(0, keepdims=True)

def effects_int(Y, l, nl):  # integer labels 0..nl-1, NTC = nl: rows = labels, label mean minus NTC mean
    M = np.asarray(sp.csr_matrix((np.ones(len(l)), (np.arange(len(l)), l)), shape=(len(l), nl + 1)).T @ Y) / np.maximum(np.bincount(l, minlength=nl + 1), 1)[:, None]; return M[:nl] - M[nl]
def half_rho(Y, l, nl, rng, gsets, n_half=N_HALF):  # mean split-half correlation (contrast, pooled) over n_half random cell halves; same halves for all gene sets
    n = len(l); Y = np.asarray(Y, np.float64); rows = np.arange(n); S_all = np.asarray(sp.csr_matrix((np.ones(n), (rows, l)), shape=(n, nl + 1)).T @ Y); N_all = np.bincount(l, minlength=nl + 1); rc = {g: [] for g in gsets}; rp = {g: [] for g in gsets}
    for _ in range(n_half):
        half = rng.random(n) < 0.5; S1 = np.asarray(sp.csr_matrix((half.astype(float), (rows, l)), shape=(n, nl + 1)).T @ Y); N1 = np.bincount(l[half], minlength=nl + 1); S2 = S_all - S1; N2 = N_all - N1
        M1 = S1 / np.maximum(N1, 1)[:, None]; M2 = S2 / np.maximum(N2, 1)[:, None]; E1 = M1[:nl] - M1[nl]; E2 = M2[:nl] - M2[nl]
        for g, m in gsets.items(): rp[g].append(flat_r(E1[:, m], E2[:, m])); rc[g].append(flat_r(cen(E1[:, m]), cen(E2[:, m])))
    return {g: (float(np.nanmean(rc[g])), float(np.nanmean(rp[g]))) for g in gsets}
def ceilings_int(Y, l, nl, rng, gsets, n_half=N_HALF): return {g: (ceiling_bound(a), ceiling_bound(b)) for g, (a, b) in half_rho(Y, l, nl, rng, gsets, n_half).items()}
def ceilings(Yh, labh, labels, rng, gsel, n=N_HALF):  # string labels; returns {gene_set: (contrast ceiling, pooled ceiling)} = ceiling_bound of the mean split-half r
    mp = {l: i for i, l in enumerate(labels)}; l = np.array([mp.get(x, len(labels) if x == "NTC" else -1) for x in labh]); ok = l >= 0
    return ceilings_int(Yh[ok], l[ok], len(labels), rng, gsel, n)

def pool_setup(Y, l, nl, cnt, GS, rng, min_cells=MIN_POOL, n_half=N_HALF):
    """Pooled out-of-fold cells: integer labels l (0..nl-1, NTC = nl, -1 = excluded), cnt = times each cell was held out. Labels with >= min_cells covered cells are kept; ceiling on the same cells."""
    cv = (cnt > 0) & (l >= 0); c = np.bincount(l[cv], minlength=nl + 1); keep = [i for i in range(nl) if c[i] >= min_cells]
    if c[nl] == 0 or len(keep) < 3: return None
    remap = np.full(nl + 1, -1); remap[keep] = np.arange(len(keep)); remap[nl] = len(keep); lm = np.where(l >= 0, remap[np.maximum(l, 0)], -1); idx = np.where(cv & (lm >= 0))[0]; nk = len(keep)
    return dict(idx=idx, lk=lm[idx], nk=nk, remap=remap, n_cov=int(cv.sum()), cl=ceilings_int(Y[idx], lm[idx], nk, rng, GS, n_half))
def pool_score(S, Y, Psum, cnt, GS):  # Psum {name: summed fold predictions (n, genes)}; returns {name: {gene_set: (r_contrast, r_pooled)}}
    idx, lk, nk = S["idx"], S["lk"], S["nk"]; Eo = effects_int(np.asarray(Y[idx], np.float64), lk, nk); out = {}
    for name, P in Psum.items():
        Ep = effects_int(P[idx] / cnt[idx][:, None], lk, nk); out[name] = {g: (flat_r(cen(Ep[:, m]), cen(Eo[:, m])), flat_r(Ep[:, m], Eo[:, m])) for g, m in GS.items()}
    return out
def fold_score(S, Yh, lh, Pf, GS, min_fold=MIN_FOLD):  # one held-out fold on the pooled label set (labels with >= min_fold cells in the fold); divide by the POOLED ceiling
    lm = np.where(lh >= 0, S["remap"][np.maximum(lh, 0)], -1); nk = S["nk"]; c = np.bincount(lm[lm >= 0], minlength=nk + 1); kp = [i for i in range(nk) if c[i] >= min_fold]
    if c[nk] == 0 or len(kp) < 3: return None
    rm = np.full(nk + 1, -1); rm[kp] = np.arange(len(kp)); rm[nk] = len(kp); sel = (lm >= 0) & (rm[np.maximum(lm, 0)] >= 0); lk = rm[lm[sel]]; Eo = effects_int(np.asarray(Yh[sel], np.float64), lk, len(kp)); out = {}
    for name, P in Pf.items(): Ep = effects_int(P[sel], lk, len(kp)); out[name] = {g: (flat_r(cen(Ep[:, m]), cen(Eo[:, m])), flat_r(Ep[:, m], Eo[:, m])) for g, m in GS.items()}
    return len(kp), out

def within_patient(Y, F, l, nl, holds, designs, alphas, GS, ceil_seed, base, rows):
    """GBM-style within-patient evaluation: Y (n, genes) log2 CPM, F (n, k) neighbor fractions, l integer labels, holds = list of boolean held-out masks (5 block folds).
    Appends one row per (design, alpha, gene set) for each fold (setting 'within': fold r / pooled ceiling) and one pooled out-of-fold row (setting 'within_pooled', fold -1). Returns the coverage dict."""
    from sklearn.linear_model import Ridge
    cnt = np.sum(holds, 0).astype(float); S = pool_setup(Y, l, nl, cnt, GS, np.random.default_rng(ceil_seed)); cov = dict(n_labelled=int((l >= 0).sum()), n_covered=int(((cnt > 0) & (l >= 0)).sum()), mean_times_held=float(cnt[cnt > 0].mean()) if (cnt > 0).any() else float("nan"))
    cov["covered_frac"] = cov["n_covered"] / max(cov["n_labelled"], 1)
    if S is None: print("skip pooled", base, flush=True); return cov
    for dn in designs:
        X = design(F, dn)
        for alpha in alphas:
            Psum = np.zeros(Y.shape)
            for fold, h in enumerate(holds):
                if h.sum() == 0: continue
                tr = ~h & (l >= 0); Pf = Ridge(alpha=alpha).fit(X[tr], Y[tr]).predict(X[h]); Psum[h] += Pf; fs = fold_score(S, Y[h], l[h], {"m": Pf}, GS)
                if fs:
                    nk, o = fs
                    for g in GS:
                        rc, rp = o["m"][g]; cc, cp = S["cl"][g]; rows.append(dict(base, gene_set=g, design=dn, alpha=alpha, setting="within", fold=fold, n_labels=nk, r_contrast=rc, r_pooled=rp, ceiling_contrast=cc, ceiling_pooled=cp, frac_contrast=rc / cc, frac_pooled=rp / cp))
            o = pool_score(S, Y, {"m": Psum}, cnt, GS)["m"]
            for g in GS: rc, rp = o[g]; cc, cp = S["cl"][g]; rows.append(dict(base, gene_set=g, design=dn, alpha=alpha, setting="within_pooled", fold=-1, n_labels=S["nk"], r_contrast=rc, r_pooled=rp, ceiling_contrast=cc, ceiling_pooled=cp, frac_contrast=rc / cc, frac_pooled=rp / cp))
    return cov

def write_coverage(path, tissue, rows):  # results/ceiling_coverage.csv: one block of rows per tissue, other tissue's rows kept
    new = pd.DataFrame(rows); new.insert(0, "tissue", tissue)
    try: old = pd.read_csv(path); old = old[old.tissue != tissue]; new = pd.concat([old, new], ignore_index=True)
    except FileNotFoundError: pass
    new.to_csv(path, index=False)

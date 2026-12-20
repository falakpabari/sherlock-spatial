"""Sparse spatial survey: how much of a tissue's cell-type context survives when only a random fraction of its cells is labelled.
Port of part G0d of niche-project notebooks/06_context.ipynb (numpy, scipy only). A random subset (`frac`) of the cells that carry a type is treated as labelled; every
other cell contributes nothing. For each query cell (the myeloid cells in G0d) the context is the type composition of the LABELLED cells in two zones:
  annulus  inner < d <= outer (50 to 100 um), excluding the query cell, its 1-hop and 2-hop graph neighbors (the contact scale, already in the target);
  ring     outer < d <= far (100 to 200 um);
a zone without any labelled cell gets all zeros. Members of the zones do not depend on the labels, so `ring_members` is computed once and reused across fractions and seeds."""
import numpy as np, scipy.sparse as sp
from scipy.spatial import cKDTree
from .graphs import build_graph


def encode_labels(labels, types):
    """Integer codes of `labels` in the order of `types`; labels not in `types` (unannotated cells) get -1."""
    ix = {t: i for i, t in enumerate(types)}
    return np.array([ix.get(t, -1) for t in labels], dtype=np.int64)


def select_labelled(codes, frac, seed):
    """Boolean mask of the labelled cells: each cell with a type (code >= 0) is labelled independently with probability `frac`, from np.random.default_rng(seed)
    (one uniform draw per cell, in cell order; frac = 1 labels every typed cell)."""
    codes = np.asarray(codes)
    return (np.random.default_rng(seed).random(len(codes)) < frac) & (codes >= 0)


def labelled_per_disc(coords, mask, radius=100.0, query_idx=None, include_self=False):
    """Number of labelled cells (mask True) within `radius` um (d <= radius) of each query cell (default: every cell); the query cell itself is not counted unless include_self."""
    coords = np.asarray(coords, float); mask = np.asarray(mask, bool); q = np.arange(len(coords)) if query_idx is None else np.asarray(query_idx)
    if not mask.any(): return np.zeros(len(q), dtype=np.int64)
    n = np.asarray(cKDTree(coords[mask]).query_ball_point(coords[q], float(radius), return_length=True), dtype=np.int64)
    return n if include_self else n - mask[q].astype(np.int64)


def ring_members(coords, query_idx=None, A=None, inner=50.0, outer=100.0, far=200.0, hops=2):
    """Zone membership of every cell for each query cell, independent of any labels. Returns (annulus, ring), two CSR matrices (n_query x n_cells) of 0/1.
    annulus: inner < d <= outer, minus the query cell and its graph neighbors up to `hops` (1 or 2); ring: outer < d <= far. A: n x n adjacency of the all-cell graph (default Delaunay-50)."""
    xy = np.asarray(coords, float); n = len(xy); q = np.arange(n) if query_idx is None else np.asarray(query_idx)
    if A is None: A = build_graph(xy, "delaunay_50")[0]
    A = sp.csr_matrix(A); A1 = A[q]; A2 = ((A1 @ A) > 0) if hops == 2 else None; tree = cKDTree(xy); ai, ap, ri, rp = [], [0], [], [0]
    for r, c in enumerate(q):
        d = np.array(tree.query_ball_point(xy[c], float(far)), dtype=np.int64); dist = np.linalg.norm(xy[d] - xy[c], axis=1)
        excl = set(A1[r].indices) | {c}
        if A2 is not None: excl |= set(A2[r].indices)
        a = [i for i, dd in zip(d, dist) if inner < dd <= outer and i not in excl]; ai += a; ap.append(len(ai)); o = d[dist > outer]; ri += list(o); rp.append(len(ri))
    mk = lambda i, p: sp.csr_matrix((np.ones(len(i)), np.array(i, dtype=np.int32), np.array(p)), shape=(len(q), n))
    return mk(ai, ap), mk(ri, rp)


def ring_fractions(members, codes, mask, n_types):
    """Type fractions (n_query x n_types, float32) among the labelled cells of each row of `members`, and the labelled count per row; rows with no labelled cell are zeros."""
    codes = np.asarray(codes); mask = np.asarray(mask, bool); idx = np.where(mask)[0]
    O = sp.csr_matrix((np.ones(len(idx)), (idx, codes[idx])), shape=(len(codes), n_types)); c = np.asarray((members @ O).todense()); s = c.sum(1, keepdims=True)
    return np.where(s > 0, c / np.maximum(s, 1), 0).astype(np.float32), s[:, 0]


def sparse_survey(coords, labels, frac, seed, query_idx=None, A=None, members=None, types=None, n_types=None, inner=50.0, outer=100.0, far=200.0, hops=2):
    """One sparse survey: label a random `frac` of the typed cells (seed `seed`) and return the context features of the query cells from those labels only.
    labels: integer codes (-1 = no type) or, with `types`, label strings. members: optional (annulus, ring) from `ring_members` to reuse across fractions and seeds.
    Returns dict: annulus, ring (n_query x n_types fractions), n_annulus, n_ring (labelled cells per zone), mask (labelled cells), members."""
    codes = encode_labels(labels, types) if types is not None else np.asarray(labels).astype(np.int64)
    if len(codes) != len(coords): raise ValueError("coords and labels differ in length")
    K = int(n_types if n_types is not None else (len(types) if types is not None else codes.max() + 1)); mask = select_labelled(codes, frac, seed)
    if members is None: members = ring_members(coords, query_idx, A, inner, outer, far, hops)
    fa, na = ring_fractions(members[0], codes, mask, K); fr, nr = ring_fractions(members[1], codes, mask, K)
    return dict(annulus=fa, ring=fr, n_annulus=na, n_ring=nr, mask=mask, members=members)

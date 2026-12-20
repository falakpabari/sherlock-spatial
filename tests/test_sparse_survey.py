"""spatialkit.sparse_survey tests (identical file in sherlock-spatial and niche-project): python -m pytest tests/test_sparse_survey.py"""
import sys
from pathlib import Path
import numpy as np, scipy.sparse as sp
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(ROOT))
import spatialkit as sk
from spatialkit import sparse_survey, select_labelled, labelled_per_disc, ring_members, ring_fractions, encode_labels, build_graph


def _cloud(n=600, K=4, seed=0):
    r = np.random.default_rng(seed); xy = r.random((n, 2)) * 600; code = r.integers(-1, K, n); return xy, code


def test_subsample_fraction_and_seed():
    code = np.random.default_rng(1).integers(-1, 3, 20000); typed = code >= 0
    for f in (0.10, 0.03, 0.01):
        m = select_labelled(code, f, 5); assert not m[~typed].any() and abs(m.sum() / typed.sum() - f) < 0.2 * f + 0.002
    assert (select_labelled(code, 0.1, 5) == select_labelled(code, 0.1, 5)).all() and (select_labelled(code, 0.1, 5) != select_labelled(code, 0.1, 6)).any()
    assert (select_labelled(code, 1.0, 0) == typed).all() and not select_labelled(code, 0.0, 0).any()
    m10, m3 = select_labelled(code, 0.10, 9), select_labelled(code, 0.03, 9); assert (m3 <= m10).all()      # same seed: the 3% set is nested in the 10% set


def test_labelled_per_disc_toy():
    xy = np.array([[0, 0], [60, 0], [100, 0], [100.5, 0], [0, 300.0]]); mask = np.array([1, 1, 1, 1, 0], bool)
    assert labelled_per_disc(xy, mask, 100.0).tolist() == [2, 3, 3, 2, 0]                                    # d <= 100 counts (a cell at exactly 100 is inside), self excluded
    assert labelled_per_disc(xy, mask, 100.0, include_self=True).tolist() == [3, 4, 4, 3, 0]
    assert labelled_per_disc(xy, np.zeros(5, bool)).tolist() == [0] * 5 and labelled_per_disc(xy, mask, 100.0, query_idx=[0, 4]).tolist() == [2, 0]


def test_labelled_per_disc_matches_bruteforce():
    xy, code = _cloud(); mask = select_labelled(code, 0.3, 2); D = np.linalg.norm(xy[:, None] - xy[None], axis=2)
    brute = ((D <= 100.0) & mask[None]).sum(1) - mask.astype(int); assert (labelled_per_disc(xy, mask, 100.0) == brute).all()


def test_ring_members_toy():
    xy = np.array([[0, 0], [10, 0], [60, 0], [150, 0], [250, 0]], float); A = sp.csr_matrix(np.array([[0, 1, 0, 0, 0], [1, 0, 0, 0, 0], [0, 0, 0, 0, 0], [0, 0, 0, 0, 0], [0, 0, 0, 0, 0]], float))
    a, r = ring_members(xy, [0], A); assert a[0].indices.tolist() == [2] and r[0].indices.tolist() == [3]          # 10 um is a neighbor and inside the inner radius; 250 is beyond 200
    A2 = sp.csr_matrix(np.array([[0, 1, 0, 0, 0], [1, 0, 1, 0, 0], [0, 1, 0, 0, 0], [0, 0, 0, 0, 0], [0, 0, 0, 0, 0]], float))
    assert ring_members(xy, [0], A2, hops=1)[0][0].indices.tolist() == [2] and ring_members(xy, [0], A2, hops=2)[0][0].indices.tolist() == []   # point 2 is a 2-hop neighbor


def test_sparse_survey_fractions_zeros_and_reuse():
    xy = np.array([[0, 0], [70, 0], [80, 0], [150, 0], [500, 500]], float); lab = np.array([0, 1, 1, 0, 2]); A = sp.csr_matrix((5, 5))
    out = sparse_survey(xy, lab, 1.0, 0, query_idx=[0], A=A, n_types=3)
    assert out["annulus"][0].tolist() == [0, 1, 0] and out["ring"][0].tolist() == [1, 0, 0] and out["n_annulus"][0] == 2 and out["n_ring"][0] == 1
    z = sparse_survey(xy, lab, 0.0, 0, query_idx=[0], A=A, n_types=3); assert not z["annulus"].any() and not z["ring"].any() and z["n_ring"][0] == 0
    out2 = sparse_survey(xy, lab, 1.0, 0, query_idx=[0], A=A, n_types=3, members=out["members"]); assert (out2["ring"] == out["ring"]).all()
    s = sparse_survey(xy, np.array(["a", "b", "b", "a", "zz"]), 1.0, 0, query_idx=[0], A=A, types=["a", "b", "c"]); assert (s["annulus"] == out["annulus"]).all()
    assert encode_labels(["b", "x"], ["a", "b"]).tolist() == [1, -1]


def _legacy(xy, code, qidx, E, K, rate, seed):
    """verbatim logic of niche-project notebooks/06_context.ipynb part G0d (members + rings), for the equivalence check"""
    n = len(xy); A = sp.coo_matrix((np.ones(len(E)), (E[:, 0], E[:, 1])), shape=(n, n)).tocsr(); A = ((A + A.T) > 0).astype(np.float32).tocsr(); A1 = A[qidx]; A2 = (A1 @ A) > 0; tree = cKDTree(xy); ai, ap, ri, rp = [], [0], [], [0]
    for r, q in enumerate(qidx):
        d = np.array(tree.query_ball_point(xy[q], 200.0)); dist = np.linalg.norm(xy[d] - xy[q], axis=1); excl = set(A1[r].indices) | set(A2[r].indices) | {q}
        a = [c for c, dd in zip(d, dist) if 50 < dd <= 100 and c not in excl]; o = d[dist > 100]; ai += a; ap.append(len(ai)); ri += list(o); rp.append(len(ri))
    Ma = sp.csr_matrix((np.ones(len(ai)), np.array(ai, np.int32), np.array(ap)), shape=(len(qidx), n)); Mr = sp.csr_matrix((np.ones(len(ri)), np.array(ri, np.int32), np.array(rp)), shape=(len(qidx), n))
    lab = (np.random.default_rng(seed).random(n) < rate) & (code >= 0); O = sp.csr_matrix((np.ones(lab.sum()), (np.where(lab)[0], code[lab])), shape=(n, K)); out = []
    for M in (Ma, Mr):
        c = np.asarray((M @ O).todense()); s = c.sum(1, keepdims=True); out.append(np.where(s > 0, c / np.maximum(s, 1), 0).astype(np.float32)); out.append(s[:, 0])
    return out[0], out[2], out[1], out[3]


def test_equals_legacy_notebook_code():
    xy, code = _cloud(800, 5, 3); A, _ = build_graph(xy, "delaunay_50"); U = sp.triu(A).tocoo(); E = np.c_[U.row, U.col]; qidx = np.where(np.random.default_rng(4).random(len(xy)) < 0.4)[0]
    mem = ring_members(xy, qidx, A)
    for rate, seed in ((1.0, 1), (0.10, 2), (0.03, 3), (0.01, 4)):
        fa, fr, na, nr = _legacy(xy, code, qidx, E, 5, rate, seed); o = sparse_survey(xy, code, rate, seed, members=mem, n_types=5)
        assert np.array_equal(o["annulus"], fa) and np.array_equal(o["ring"], fr) and np.array_equal(o["n_annulus"], na) and np.array_equal(o["n_ring"], nr)

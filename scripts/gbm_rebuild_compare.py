"""Compare every rebuilt GBM patient input with the original file: exact equality or max abs difference, shapes, dtypes, row and column order.
Usage: python scripts/gbm_rebuild_compare.py <original patients dir> <rebuilt patients dir> <out csv>"""
import sys, os, json, numpy as np, pandas as pd, scipy.sparse as sp
O, R, OUT = sys.argv[1:4]; rows = []
def add(p, f, key, **kw): rows.append(dict(patient=p, file=f, key=key, **kw))
def cmp_arr(p, f, key, a, b):
    if a.shape != b.shape: add(p, f, key, status="SHAPE DIFFERS", shape_orig=str(a.shape), shape_new=str(b.shape)); return
    if a.dtype.kind in "fiub" and b.dtype.kind in "fiub":
        eq = bool(np.array_equal(a, b)); d = float(np.nanmax(np.abs(a.astype(np.float64) - b.astype(np.float64)))) if a.size else 0.0
        add(p, f, key, status="identical" if eq else "differs", shape_orig=str(a.shape), shape_new=str(b.shape), dtype_orig=str(a.dtype), dtype_new=str(b.dtype), max_abs_diff=d, n_elements_differ=int((a != b).sum()), n_rows_differ=int((a != b).reshape(len(a), -1).any(1).sum()) if a.ndim else int(a != b))
    else:
        eq = bool((a == b).all()); add(p, f, key, status="identical" if eq else "differs", shape_orig=str(a.shape), shape_new=str(b.shape), dtype_orig=str(a.dtype), dtype_new=str(b.dtype), n_elements_differ=int((a != b).sum()))
def walk(d):
    for r_, _, fs in os.walk(d):
        for f in fs: yield os.path.relpath(os.path.join(r_, f), d)
for p in sorted(os.listdir(O)):
    for f in sorted(walk(os.path.join(O, p))):
        a_, b_ = os.path.join(O, p, f), os.path.join(R, p, f)
        if not os.path.exists(b_): add(p, f, "", status="MISSING in rebuild"); continue
        same_bytes = open(a_, "rb").read() == open(b_, "rb").read()
        if f.endswith(".npy"): cmp_arr(p, f, "", np.load(a_), np.load(b_))
        elif f.endswith(".npz"):
            try: A, B = sp.load_npz(a_), sp.load_npz(b_); cmp_arr(p, f, "dense", A.toarray(), B.toarray()); add(p, f, "format", status="identical" if (A.format == B.format and A.dtype == B.dtype) else "differs", dtype_orig=str(A.dtype), dtype_new=str(B.dtype))
            except Exception:
                A, B = np.load(a_), np.load(b_)
                for k in sorted(set(A.files) | set(B.files)):
                    if k not in A.files or k not in B.files: add(p, f, k, status="key missing"); continue
                    cmp_arr(p, f, k, A[k], B[k])
        elif f.endswith(".csv"):
            A, B = pd.read_csv(a_, low_memory=False), pd.read_csv(b_, low_memory=False)
            add(p, f, "columns", status="identical" if list(A.columns) == list(B.columns) else "differs", shape_orig=str(A.shape), shape_new=str(B.shape))
            for c in A.columns:
                if c not in B.columns: add(p, f, c, status="column missing"); continue
                if len(A) != len(B): add(p, f, c, status="ROWS DIFFER", shape_orig=str(len(A)), shape_new=str(len(B))); continue
                x, y = A[c].values, B[c].values
                if A[c].dtype.kind in "fiub" and B[c].dtype.kind in "fiub": cmp_arr(p, f, c, x, y)
                else: n = int((pd.Series(x).astype(str).values != pd.Series(y).astype(str).values).sum()); add(p, f, c, status="identical" if n == 0 else "differs", n_elements_differ=n)
        elif f.endswith(".json"):
            A, B = json.load(open(a_)), json.load(open(b_))
            def flat(d, pre=""):
                if isinstance(d, dict):
                    for k, v in d.items(): yield from flat(v, pre + "/" + str(k))
                elif isinstance(d, list):
                    for i, v in enumerate(d): yield from flat(v, pre + "[%d]" % i)
                else: yield pre, d
            fa, fb = dict(flat(A)), dict(flat(B))
            for k in sorted(set(fa) | set(fb)):
                va, vb = fa.get(k), fb.get(k)
                if isinstance(va, (int, float)) and isinstance(vb, (int, float)) and not isinstance(va, bool): add(p, f, k, status="identical" if va == vb else "differs", max_abs_diff=abs(va - vb), orig=va, new=vb)
                else: add(p, f, k, status="identical" if va == vb else "differs", orig=str(va)[:80], new=str(vb)[:80])
        else: add(p, f, "", status="identical" if same_bytes else "differs")
        add(p, f, "(bytes)", status="byte-identical" if same_bytes else "bytes differ")
for p in sorted(os.listdir(R)):
    for f in sorted(walk(os.path.join(R, p))):
        if not os.path.exists(os.path.join(O, p, f)): add(p, f, "", status="EXTRA in rebuild")
T = pd.DataFrame(rows); T.to_csv(OUT, index=False); pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500); pd.set_option("display.max_colwidth", 60)
print(T[T.status.isin(["identical", "byte-identical"]) == False].to_string()); print(T.groupby(["patient", "status"]).size())

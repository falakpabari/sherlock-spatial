"""Breadth suite: loader of the SIMVI melanoma CosMx file (Zenodo 14708000), shared by scripts/breadth_a.py and scripts/breadth_b_melanoma.py. Outcome / clinical columns and the author niche column are not read.
Coordinates: obsm['spatial'] (CosMx global pixels) x 0.18 um. Expression: log2(1 + CP10K) over the 960 genes (X = raw integer counts). Neighbour types: the 8 coarse types of the preregistration.
Section = (patient CPID_str, TMA core fov); unit = patient."""
import numpy as np, h5py
MD5 = "679da7c91a3563fc412eef5edbac851c"; UM_PER_PX = 0.18
TYPES = ["T CD8", "T/NK other", "macrophage", "tumour", "B/plasma", "fibroblast", "endothelial", "other"]
MAP = {"T CD8 memory": "T CD8", "T CD8 naive": "T CD8", "Treg": "T/NK other", "NK": "T/NK other", "macrophage": "macrophage", "B-cell": "B/plasma", "plasmablast": "B/plasma", "fibroblast": "fibroblast", "endothelial": "endothelial", "pDC": "other", "mast": "other", **{f"Tumor_{x}": "tumour" for x in "abcdef"}}

def load(data_root):
    f = h5py.File(data_root / "sherlock-spatial-data/external/zenodo_14708000/Melanoma_5612.h5ad", "r")
    def col(k):
        g = f["obs"][k]
        if isinstance(g, h5py.Group): c = np.array([x.decode() for x in g["categories"][:]], dtype=object); return c[g["codes"][:]]
        return np.array([x.decode() if isinstance(x, bytes) else x for x in g[:]])
    cls = col("celltype").astype(str); pat = col("CPID_str").astype(str); fov = col("fov").astype(str)
    xy = np.asarray(f["obsm"]["spatial"][:], np.float64) * UM_PER_PX
    M = f["X"][:].astype(np.float64); assert np.abs(M - np.round(M)).max() == 0 and M.min() >= 0
    X = (np.log1p(M / np.maximum(M.sum(1, keepdims=True), 1) * 1e4) / np.log(2)).astype(np.float32)
    code = np.array([TYPES.index(MAP[c]) for c in cls])
    return dict(X=X, xy=xy, code=code, celltype=cls, patient=pat, section=np.array([f"{p}_{v}" for p, v in zip(pat, fov)]), types=list(TYPES), genes=np.array([x.decode() for x in f["var"]["_index"][:]]))

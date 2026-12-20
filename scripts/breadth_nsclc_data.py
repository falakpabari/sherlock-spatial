"""Breadth suite: loader of the CosMx NSCLC data (He 2022; 8 slides, 5 patients), shared by the focal rule, scripts/breadth_a.py and scripts/breadth_b_nsclc.py.
Input = the compact per-slide files written by niche-project scripts/prepare_external.py (steps lung_labels, lung_compact; not modified): counts.npz (960 genes; negative and control probes dropped),
obs.csv (author cell_type from the Giotto object, 'unlabeled' where absent; x_um, y_um = CenterX/Y_global_px x UM_PER_PX), genes.csv. All cells are kept (flagged and unlabeled ones too), as niche.data.load_nsclc.
Expression: ln(1 + CP10K) over the 960 genes (as niche.data.load_nsclc). Coarse neighbour types: the 9 types of niche.data.load_nsclc. Section = slide, unit = patient.
NSCLC_DATA = directory with one folder per slide."""
import os, numpy as np, pandas as pd, scipy.sparse as sp
UM_PER_PX = 0.18   # as written by prepare_external.py
SLIDES = ["Lung5_Rep1", "Lung5_Rep2", "Lung5_Rep3", "Lung6", "Lung9_Rep1", "Lung9_Rep2", "Lung12", "Lung13"]
TYPES = ["B/plasma", "T/NK", "endothelial", "epithelial", "fibroblast", "mast", "myeloid", "neutrophil", "tumor"]
# He 2022 label -> candidate reference group (preregistration, NSCLC focal-type rule step 2)
CANDIDATE_LABELS = {"B cell": ["B-cell"], "Plasmablast": ["plasmablast"], "NK cell": ["NK"], "T cell CD4": ["T CD4 naive", "T CD4 memory"], "T cell CD8": ["T CD8 naive", "T CD8 memory"], "T cell regulatory": ["Treg"],
                    "Endothelial": ["endothelial"], "Epithelial": ["epithelial"], "Fibroblast": ["fibroblast"], "Conventional dendritic cell": ["mDC"], "Plasmacytoid dendritic cell": ["pDC"], "Macrophage": ["macrophage"], "Monocyte": ["monocyte"], "Neutrophil": ["neutrophil"]}
# Amendment A2 lineages, dataset labels
LINEAGE_LABELS = {"myeloid": ["macrophage", "monocyte", "mDC", "pDC", "neutrophil", "mast"], "lymphoid": ["B-cell", "plasmablast", "NK", "T CD4 naive", "T CD4 memory", "T CD8 naive", "T CD8 memory", "Treg"],
                  "stromal": ["endothelial", "fibroblast"], "epithelial or tumour": ["epithelial", "tumor 5", "tumor 6", "tumor 9", "tumor 12", "tumor 13"]}

def coarse(t):   # niche.data._nsclc_coarse; None = unlabelled
    if t == "unlabeled": return None
    if t.startswith("tumor"): return "tumor"
    return {"epithelial": "epithelial", "fibroblast": "fibroblast", "endothelial": "endothelial", "macrophage": "myeloid", "monocyte": "myeloid", "mDC": "myeloid", "pDC": "myeloid", "neutrophil": "neutrophil", "mast": "mast",
            "B-cell": "B/plasma", "plasmablast": "B/plasma"}.get(t, "T/NK" if (t.startswith("T ") or t in ("Treg", "NK")) else None)

def data_dir(): return os.environ["NSCLC_DATA"]

def load_obs():
    return pd.concat([pd.read_csv(os.path.join(data_dir(), s, "obs.csv")) for s in SLIDES], ignore_index=True)

def load():
    o = load_obs(); Xs = []; genes = None
    for s in SLIDES:
        g = pd.read_csv(os.path.join(data_dir(), s, "genes.csv")).iloc[:, 0].tolist(); assert genes is None or g == genes; genes = g
        Xc = sp.load_npz(os.path.join(data_dir(), s, "counts.npz")).tocsr().astype(np.float32); tot = np.asarray(Xc.sum(1)).ravel(); Xs.append(np.log1p(sp.diags(1e4 / np.maximum(tot, 1)) @ Xc).tocsr().astype(np.float32))
    cls = o.cell_type.astype(str).values; code = np.array([TYPES.index(c) if c else -1 for c in map(coarse, cls)])
    return dict(X=sp.vstack(Xs).tocsr(), xy=o[["x_um", "y_um"]].values.astype(np.float64), code=code, celltype=cls, patient=o.patient.astype(str).values, section=o["sample"].astype(str).values, types=list(TYPES), genes=np.array(genes))

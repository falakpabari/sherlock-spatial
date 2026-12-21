"""Breadth suite: loader of the GBM Xenium data (4480 niche-project; 4 patients, one section each: SNU18 = S6, SNU21 = SNU21, SNU25 = S34, SNU33 = SNU33), shared by scripts/breadth_a.py and scripts/breadth_b_gbm.py.
Input = the per-patient 4480 inputs (niche-project scripts/prepare_gbm.py, steps export_patients and export_context_inputs), GBM_PATIENTS = directory with <patient>/genes.txt and <patient>/step10/{all_obs.csv, all_counts.npz, all_total.npy}.
All annotated cells of the section are kept (as the 4480 all-cell graph); the authors' `major` label (11 types) is the neighbour type, 'unlabeled' cells are no type. Coordinates: Xenium centroids in um.
Expression: ln(1 + CP10K) over the 347 genes of genes.txt, CP10K on the total count over the 348-gene panel (all_total.npy); this equals the 4480 xenium_expr.npy on the exported myeloid cells.
Fine author cell type (`celltype` of the authors' table, GBM_LABELS = xenium_4samples_meta.data.csv, matched on sample and barcode) is used only for the direction B control strata (patient x author cell type, as NSCLC).
Focal: the 4480 myeloid set, `major` in {myeloid, microglia} (niche-project config.yaml data.myeloid_major; prepare_gbm `is_myeloid`). Section = unit = patient."""
import os, json, numpy as np, pandas as pd, scipy.sparse as sp
PATS = ["SNU18", "SNU21", "SNU25", "SNU33"]
TYPES = ["OPC", "astrocyte", "endothelial", "fibroblast", "lymphoid", "microglia", "myeloid", "neoplastic", "neurons", "oligodendrocyte", "pericytes"]   # niche-project results/type_frequencies_raw.json "types"
FOCAL_MAJOR = ["myeloid", "microglia"]
SAMPLE = {"SNU18": "S6", "SNU21": "EGFR-4", "SNU25": "S34", "SNU33": "s1-3"}   # niche-project config.yaml data.sections

def data_dir(): return os.environ["GBM_PATIENTS"]

def load():
    Xs, obs = [], []; genes = None
    for p in PATS:
        d = os.path.join(data_dir(), p); g = open(os.path.join(d, "genes.txt")).read().split("\n"); assert genes is None or g == genes; genes = g
        o = pd.read_csv(os.path.join(d, "step10/all_obs.csv")); o["patient"] = p; o["sample"] = p; obs.append(o)
        C = sp.load_npz(os.path.join(d, "step10/all_counts.npz")).tocsr().astype(np.float32); tot = np.load(os.path.join(d, "step10/all_total.npy")).astype(np.float32); assert C.shape == (len(o), len(g)) and len(tot) == len(o)
        Xs.append(sp.csr_matrix(np.log1p(sp.diags(1e4 / np.maximum(tot, 1)) @ C)).astype(np.float32))
    o = pd.concat(obs, ignore_index=True)
    sub = o.major.astype(str).values.copy()
    if os.environ.get("GBM_LABELS"):
        L = pd.read_csv(os.environ["GBM_LABELS"], usecols=["sample", "bc", "celltype"], low_memory=False); L = L.set_index(L["sample"].astype(str) + "|" + L["bc"].astype(str)).celltype
        f = L.reindex((o.patient.map(SAMPLE) + "|" + o.cell_id.astype(str)).values).values; ok = pd.notna(f) & (pd.Series(f).astype(str).str.len() > 0).values; sub[ok] = f[ok].astype(str)
    cls = o.major.astype(str).values; code = np.array([TYPES.index(c) if c in TYPES else -1 for c in cls])
    return dict(X=sp.vstack(Xs).tocsr(), xy=o[["x", "y"]].values.astype(np.float64), code=code, celltype=cls, patient=o.patient.values.astype(str), section=o["sample"].values.astype(str), types=list(TYPES), genes=np.array(genes), is_myeloid_4480=o.is_myeloid.values.astype(bool), subtype=sub)

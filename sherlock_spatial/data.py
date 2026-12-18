"""Data locations and shared expression helpers. SPATIAL_DATA moves the data folder (default <repo>/data); SPATIAL_INPUT points to spatial_input_myeloid.h5ad."""
import os
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent.parent          # repo root
DATA = Path(os.environ.get("SPATIAL_DATA", HERE / "data"))
H5 = DATA / "h5ad"                                     # per-section AnnData made by scripts/01_prepare_sections.py: <section>.h5ad
CELLCHATDB = DATA / "CellChatDB.human.rda"             # CellChat human ligand-receptor database (third party, not committed)
INPUT = Path(os.environ.get("SPATIAL_INPUT", DATA / "spatial_input_myeloid.h5ad"))   # processed SHERLOCK input built by scripts/02_build_input.py (not committed)
MYELOID_63 = HERE / "results/myeloid_state_63_genes.csv"       # the 63 myeloid-state panel genes
SPILLOVER_285 = HERE / "results/spillover_285_genes.csv"       # the other 285 panel genes

def lcpm(M): return np.log2(1e4 * M / np.maximum(M.sum(1, keepdims=True), 1e-9) + 1)

"""Single place for data locations. Set SPATIAL_DATA to move the data folder (default: <repo>/data)."""
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent          # repo root
DATA = Path(os.environ.get("SPATIAL_DATA", HERE / "data"))
H5 = DATA / "h5ad"                                     # per-section AnnData made by scripts/prepare_sections.py: <section>.h5ad
CELLCHATDB = DATA / "CellChatDB.human.rda"             # CellChat human ligand-receptor database (third party, not committed)
MYELOID_63 = HERE / "results/spatial_input/myeloid_state_63_genes.csv"   # committed list of the 63 myeloid-state panel genes

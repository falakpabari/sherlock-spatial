Bruker Spatial Biology CosMx-Cell-Profiles (https://github.com/Nanostring-Biostats/CosMx-Cell-Profiles). The profile and cell-count files (Human/LungCancer_6k, Human/SkinCancer_6k) are not committed here:
run `python3 -I scripts/breadth_fetch_reference.py` to download them at a pinned commit into data/bruker_cosmx/ (git-ignored) with sha256 verification.
They are under Bruker's "Data License Agreement for Non-Commercial Use" (copy: LICENSE_Bruker_CosMx-Cell-Profiles.txt), not this repository's MIT license. Link to Bruker: www.nanostring.com
nsclc_candidate_map.json and melanoma_candidate_map.json are ours (candidate focal group -> reference types; docs/GENE_SETS.md, section "Breadth suite: CosMx references").

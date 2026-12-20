# Inspection: Huntington disease frontal cortex MERFISH (Dryad 10.5061/dryad.fj6q57485): NOT DONE (download blocked)

Date 2026-12-20. Status: the file adata_short_all.h5ad was not obtained, so no label, panel or donor table was inspected. What was tried: Dryad API file download (https://datadryad.org/api/v2/files/5113311/download) returned 401 "must have current bearer token"; the web download (https://datadryad.org/downloads/file_stream/5113311) returned 403 to curl; the Chrome extension did not respond. Not worked around (no token, no user-agent change). The owner can download adata_short_all.h5ad (1,434,536,520 B, sha256 417fcdaa8299deb74bb29d7bc2769bc55a75840f21d2779aa6c04b5338e6df46 per the Dryad file list) in a browser to ~/Desktop/BMCS4480/sherlock-spatial-data/external/dryad_fj6q57485/; then scripts/inspect_h5ad_labels.py fills this file.

Update 2026-12-20: the owner's download is blocked by Dryad's new-account rule (downloads disabled for 3 weeks). Status: "pending, download via a lab account". The suite proceeds without the Huntington dataset; its row stays empty in the breadth table until the file arrives; design and rules are unchanged for when it does.

## What is known without the file (Dryad record and README, CC0, version 8 of 2026-12-18)
- adata_short_all.h5ad: "MM-188 MERFISH data for 6 Controls and 8 HD cortices", 428,973 cells x 188 genes. X total-count normalised and log1p; obsm X_raw (raw counts), X_spatial, X_pca, X_umap.
- obs fields: volm, n_genes_by_counts, total_counts, leiden, sample, HD (True or False), patient, batch, cluster_names (type or subtype), cluster_general (major type), BBData ('new' = extended dataset, 'old' = original dataset). No region, Braak or layer column in this file's README (cortical layer and aggregate fields belong to the 1,128-gene file adata_AGG_CAG.h5ad: 4 controls + 5 HD, 185,721 cells, 1.80 GB; and C4_ref.h5ad: one control, 29,767 cells).
- Region: "frontal cortex" (record title/abstract: human cortical tissue; exact area not stated in the README).
- Paper: Cell, doi 10.1016/j.cell.2026.09.064 (primary article per Dryad).

## Items to fill after the file is opened (labels, panel and donor table only; no expression value)
Label vocabulary (cluster_general, cluster_names) with cell counts; neuron class list (excitatory and inhibitory); donors (`patient`) with HD flag and cells per donor and per `sample`; coordinate units; the 188 panel genes and the number present in the Allen trimmed_means.csv; rule A and rule B focal and other counts on that overlap; stop-rule outcome (under 15 genes on either side under rule A or B means direction B is all-genes only).

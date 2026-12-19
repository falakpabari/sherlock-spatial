# E7: SEA-AD MERFISH (MTG) nuclear-count availability

Scoping from documentation pages only; no bucket listing or download was done (listing the bucket was not allowed). File names/sizes in the bucket are therefore unverified.

| Item | Finding | Source |
|---|---|---|
| Panel / cohort | 140-gene MERFISH panel, 69 sections from 27 SEA-AD donors (Gabitto et al., Nat Neurosci 2024) | https://pmc.ncbi.nlm.nih.gov/articles/PMC11614693/ |
| Imaging | Vizgen MERSCOPE; DAPI + PolyT stain; instrument "automatically decoded into transcript location data and a cell-by-gene table" | same paper, Methods |
| Segmentation | Cellpose cyto2 2D cell segmentation combined with Cellpose nuclei-only segmentation (DAPI, CLAHE), fused with the "harmonize" strategy; run on a single z plane (z3, else z4); postprocessing in vizgen-postprocessing container v0.0.5 | same paper, Methods |
| What the paper says is released | "Cell-by-gene matrices containing spatial coordinates from MERFISH data" in AWS bucket sea-ad-spatial-transcriptomics, also viewable on Allen Brain Cell Atlas. No mention of detected-transcript tables, nucleus masks or nuclear counts in the data availability text | same paper |
| AWS registry | Bucket sea-ad-spatial-transcriptomics (us-west-2, no AWS account needed, "Spatial transcriptomics data files"); licence = Allen Institute Terms of Use; page does not list file names | https://registry.opendata.aws/allen-sea-ad-atlas/ |
| Portal download page | Single MERFISH entry linking to bucket index (https://sea-ad-spatial-transcriptomics.s3.amazonaws.com/index.html); no file list on page | https://brain-map.org/explore/seattle-alzheimers-disease/seattle-alzheimers-disease-brain-cell-atlas-download |
| Code repo | Spatial Transcriptomics folder notebooks: 00 h5ad walkthrough, 03 create complete h5ad (combines segmentation and mapping results per section), 04-07 comparisons. README mentions per-section AnnData; no transcript or nucleus files named | https://github.com/AllenInstitute/SEA-AD_2024 |
| File size | Third-party repo reports an MTG MERFISH h5ad of ~500 MB, no data use agreement (secondary source, unverified): https://github.com/hwilner/sea-ad-spatial-progression-niches | secondary |
| CELLxGENE | Collection 1ca90a2d-... covers snRNA/snMultiome (MTG, ~1.38M cells); no MERFISH dataset confirmed there | https://cellxgene.cziscience.com/collections/1ca90a2d-2943-483d-b678-b809bf464c30 |

Existence summary
- Per-cell count matrix with coordinates (h5ad): documented as released.
- Detected-transcript (spot) coordinates table: NOT documented as released (unverified; may exist as raw MERSCOPE output but not stated).
- DAPI images / nucleus masks / cell boundary polygons: NOT documented as released.
- Per-cell nuclear vs cytoplasmic counts: not documented; the h5ad holds whole-cell counts from fused Cellpose segmentation.

Can a nucleus-only count matrix be built? Not from what is documented. It needs transcript x,y positions plus nucleus masks (or DAPI). If the bucket does contain per-section transcript files or masks (check by reading the index.html page in a browser, or ask Allen helpdesk), it would be possible; otherwise it would require raw MERSCOPE output from Allen on request. Treat as "probably not buildable from the public h5ad".

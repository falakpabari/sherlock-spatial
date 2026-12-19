# Email DRAFT to Allen Institute (for the owner to send; NOT sent)

## Findings first (bucket listing worked; no objects downloaded)
Public REST listing of https://sea-ad-spatial-transcriptomics.s3.amazonaws.com/ (list-type=2, delimiter=/) succeeded on 2026-12-18.
- Top level: index.html (36,726 B) and folders caudate_nucleus/, hippocampus/, medial-entorhinal-cortex/, middle-temporal-gyrus/.
- middle-temporal-gyrus/: 28 donor folders (H20.33.001 ... H21.33.040), all_donors-h5ad/ and combined_anndata_object/ (both hold SEAAD_MTG_MERFISH.2024-12-11.h5ad, 497,737,587 B). The paper says 27 donors; the bucket has 28 donor prefixes (difference unexplained, unverified).
- Per section (75 sections in 28 donors): DAPI_Max.tif (16.3 to 26.8 GB each in the three donors checked), PolyT_Max.tif (same size), cellpose-detected_transcripts.csv (0.13 to 1.96 GB; sum over 75 files = 55.6 GB), plus 12 Aux1_Max.tif and 2 polyT_Max.tif elsewhere. Examples: H20.33.001/1194111462: DAPI 20,436,039,156 B, transcripts 1,702,209,267 B; H21.33.040/1296199298: transcripts 308,150,601 B.
- The detected-transcript CSV header (first 1.5 KB read by HTTP range): Unnamed: 0, barcode_id, global_x, global_y, global_z, x, y, fov, gene, transcript_id, cell_id (cell_id = -1 when unassigned). There is NO nucleus flag, NO nucleus mask, NO cell-boundary polygons or label images in the bucket.
- Consequence: the transcripts are already public, so the email asks only for what is missing: nucleus masks (or per-transcript nucleus assignment) and cell masks/boundaries. Nucleus masks could in principle be re-derived from the 16 to 27 GB DAPI images, but the exact Cellpose nuclei labels used for the h5ad are preferable.
- Other buckets: hippocampus/combined_anndata_object/1444211893_HPF_mapped.h5ad 107,711,584 B; medial-entorhinal-cortex/combined_anndata_object/1444201261_MEC_mapped.h5ad 75,877,782 B; caudate_nucleus/combined_anndata_object/CaH_Xenium.2026-01-07.h5ad 3,133,846,231 B (Xenium).
- Terms: Allen Institute Terms of Use https://alleninstitute.org/terms-of-use/ ; citation policy https://alleninstitute.org/citation-policy/ ; docs: https://registry.opendata.aws/allen-sea-ad-atlas/ and https://brain-map.org/explore/seattle-alzheimers-disease/seattle-alzheimers-disease-brain-cell-atlas-download

## Contact (verified on pages)
- awspublicdataset@alleninstitute.org : listed as the contact on the AWS Open Data registry page for these buckets (https://registry.opendata.aws/allen-sea-ad-atlas/). Best address for a request about the S3 files.
- Allen Community Forum, public: https://community.brain-map.org/ (no SEA-AD category; use Technical https://community.brain-map.org/c/technical/8 or Science /c/science/9).
- SEA-AD code repo says to direct questions to the forum or corresponding authors Ed Lein, C. Dirk Keene, Michael Hawrylycz: https://github.com/AllenInstitute/SEA-AD_2024 . Their emails were not captured here; do not guess them.
- The download page itself has no contact address.

## Draft (two paragraphs)
To: awspublicdataset@alleninstitute.org
Subject: Request: nucleus and cell masks for SEA-AD MTG MERFISH (sea-ad-spatial-transcriptomics bucket)

Dear Allen Institute data team,

I am a [AFFILIATION: Columbia University, Azizi Lab, MS in Computer Science] student working on a non-commercial research project that uses the SEA-AD MTG MERFISH release (SEAAD_MTG_MERFISH.2024-12-11.h5ad; Gabitto et al., Nat Neurosci 2024). I want to build a nucleus-anchored control for transcript spillover between neighbouring cells: counts restricted to transcripts that fall inside each cell's nucleus, depth-matched to the whole-cell counts, so that I can test whether neighbour-composition effects on neuronal expression survive when cytoplasmic spillover is removed. I found that the per-section cellpose-detected_transcripts.csv files and the DAPI_Max.tif images are already in s3://sea-ad-spatial-transcriptomics/middle-temporal-gyrus/<donor>/<section>/, thank you for releasing them. What I cannot find is how nuclei were assigned.

Could you please share, for the MTG MERFISH sections (all 75 if possible, otherwise any subset you are able to provide): (1) the Cellpose nuclei-only segmentation label images (one per section, with pixel-to-micron transform) or, equivalently, a per-transcript nucleus flag or nucleus ID for the detected transcripts; (2) the final fused cell segmentation label images or cell boundary polygons whose IDs match the cell_id column of cellpose-detected_transcripts.csv and the h5ad; and (3) a short note on the coordinate convention (global_x/global_y versus x/y, units) and on how cell_id = -1 transcripts arise. If these exist only inside the vizgen-postprocessing outputs, those would work too. I will use the files only for non-commercial research, follow the Allen Institute Terms of Use and Citation Policy, and cite Gabitto et al. 2024. Thank you for your time and for the SEA-AD resource.

Best regards,
[NAME]
[EMAIL]
[AFFILIATION: Columbia University, Azizi Lab, MS in Computer Science]

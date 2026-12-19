# GBM in situ datasets with myeloid labels and >= 3 patients (shortlist; no downloads)

Built from results/followup/gbm_insitu_datasets.csv; each row re-read on its page 2026-12-18. Full columns: gbm_myeloid_labeled_shortlist.csv. Free disk: 1.8 GB. "unverified" = not confirmed on a fetched page.

| Order | Dataset | Patients / sections | Panel | Myeloid label granularity | Files needed | Size | > 2 GB | Fits 1.8 GB | Licence |
|---|---|---|---|---|---|---|---|---|---|
| 1 | F1 GBM-Space Xenium, BioStudies S-BIAD2898 (https://www.ebi.ac.uk/biostudies/BioImages/studies/S-BIAD2898) | 8 tumours / 17 sections | 315 | unverified (annotation file list says "Tangram labels" + segmentation; microglia vs macrophage state split not confirmed) | per section *-spatialdata.zarr.zip (table with expression, labels, coordinates; also image) under https://ftp.ebi.ac.uk/biostudies/fire/S-BIAD/898/S-BIAD2898/Files/315-plex/ | 1.67 to 8.44 GB each; 17 files = 92.9 GB; one smallest section per tumour = 32.7 GB | 16 of 17 | only AT10-BRA-5-FO-4 (1.67 GB, borderline) | CC BY 4.0 |
| 2 | F2 Khan/Petti Xenium, Zenodo 20709378 (https://zenodo.org/records/20709378) | 8 patients / 15 sections | 362 | broad "myeloid" only (limited probes) | paired_xenium_object_list_with_broadcelltype_annotations.rds (R) or Combined_Xenium_..._Aggregated_GBM.rds | 4.5 GB or 6.0 GB | both | no | CC BY 4.0 |
| 3 | F6 GRIT-Atlas, Zenodo 18009414 (https://zenodo.org/records/18009414) | CosMx patients unverified | unverified | unverified | CosMx objects NOT seen in the record's file list (Myeloid.zip 4.0 GB is probably scRNA) | record 22.3 GB | yes | no | CC BY 4.0 on record (earlier note said CC0; conflict) |
Excluded: Onubogu (2 patients), 10x FFPE GBM (1), Moffet (1 per platform), Greenwald (protein), Sonpatki F0 (already analysed: SNU18/21/25/33; unseen patients S1,S2,S5,S6 are 5.0 to 13.5 GB each, contents unverified, Zenodo https://zenodo.org/records/17622242).

## Which fit the disk
- Nothing fits comfortably. F1 smallest section (1.67 GB) leaves ~0.1 GB; every other file needs an external drive (F1 8 tumours: ~33 GB minimum; F2: 4.5 to 10.5 GB) or streaming. Streaming only the zarr table via HTTP range reads of the .zarr.zip is possible in principle (untested; zarr zips are uncompressed-store candidates, unverified).
- F1 raw Xenium bundles (8 to 38 GB each, 423 GB for 17) are not needed unless transcripts are wanted for a spillover control.

## Recommended order
1. F1 (8 tumours, Xenium like SNU21, includes segmentation and points so nucleus/transcript controls are possible later). First step before any download: read the Nature paper methods/Extended Data or the zarr table's obs columns (via a streamed read of one small section) to confirm myeloid label levels.
2. F2: coarser myeloid labels than F1 may be, but 8 more patients on a different panel (362) and a smaller download; use as the second set or as the fallback if F1 is too large.
3. F6 only after confirming CosMx patients/files.

## Questions for owner / Lingting
- Are broad "myeloid" labels sufficient for the myeloid-state expression model, or must microglia/macrophage subtypes exist (decides F1 vs F2)?
- Is a different panel (315 or 362 vs 348, overlap with the 63/285 gene sets to be computed) acceptable for a replication?
- Is an external drive available (F1 needs ~33 GB)?
Unverified: F1 and F6 label levels, F1/F2 cell counts, F6 patients, F1 table contents, licences for F6.

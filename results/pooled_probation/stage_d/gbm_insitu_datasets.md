# Table F: public glioblastoma in situ datasets with cell-type labels

Full columns in gbm_insitu_datasets.csv. Scoping only; nothing downloaded. "unverified" = not confirmed on a fetched page (nature.com blocked fetches).

| ID | Dataset / citation | Platform | Patients / samples | Panel | Cells | Access (URL) | Size | Licence | Myeloid states? |
|---|---|---|---|---|---|---|---|---|---|
| F0 (reference) | Sonpatki et al., Nat Commun 17:2951 (2026) | Xenium | 4 named (SNU18/21/25/33); Zenodo holds more (S1,S2,S5,S6,SNU21 + buckets 2-3): total unverified | 348 | unverified | Zenodo 17622242 https://zenodo.org/records/17622242 | 37.1 GB bucket 1 (SNU21 1.3 GB) | CC BY 4.0, open | not stated |
| F1 | de Jong et al., Nature 2026 (GBM-Space) | Xenium | 8 tumours / 17 sections (comp. 1; atlas 12 tumours) | 315 | unverified | BioStudies S-BIAD2898 https://www.omicsdi.org/dataset/bioimages/S-BIAD2898 | not stated (SpatialData + Onboard bundles) | not stated | tied to myeloid heterogeneity in abstract; labels unverified |
| F2 | Khan ... Petti, bioRxiv 2025 | Xenium | 8 pts / 15 sections | 362 | not stated | Zenodo 20709378 https://zenodo.org/records/20709378 | Xenium .rds 6.0 + 4.5 GB | CC BY 4.0, open | broad "myeloid" only (E-/M-MDSC-like) |
| F3 | 10x FFPE GBM, IO panel + custom | Xenium | 1 donor | 380 | 816,769 | https://www.10xgenomics.com/datasets/ffpe-human-brain-cancer-data-with-human-immuno-oncology-profiling-panel-and-custom-add-on-1-standard | unverified | CC BY 4.0 | graph clusters only |
| F4 | 10x Xenium Human Brain Preview (GBM section) | Xenium | unverified | unverified | unverified | https://www.10xgenomics.com/datasets/xenium-human-brain-preview-data-1-standard | unverified | unverified | no |
| F5 | Moffet et al., Neuro-Oncol Adv 2023 | CosMx + Xenium | 1 GBM each | ~1000 / n.s. | 11,269 / 133,548 | Mendeley 10.17632/wc8tmdmsxm https://data.mendeley.com/datasets/wc8tmdmsxm/3 | unverified | CC BY 4.0 | unverified |
| F6 | GRIT-Atlas, Wang et al., bioRxiv 2025 | CosMx (+Visium, scRNA) | CosMx pts unverified | n.s. | 406,689 | Zenodo 18009414 https://zenodo.org/records/18009414 | n.s. | CC0 | MES-like niche labels; myeloid in CosMx unverified |
| F7 | Onubogu et al., JCI Insight 2024 | CosMx | 2 pts / 4 samples | 1030 | 52,588 | no accession https://insight.jci.org/articles/view/179853 | unverified | paper CC BY; data unverified | macrophage subclusters (perivascular, hemorrhage) |
| F8 | Greenwald et al., Cell 2024 | CODEX protein + Visium | 12 GBM CODEX | protein | unverified | Zenodo 12624860 https://zenodo.org/records/12624860 | 25.3 GB | CC BY 4.0 | Visium macrophage metaprograms; context only |
| F9 | Ruiz-Moreno GBmap, Neuro-Oncol 2025 | scRNA atlas | 240 pts | WTA | 1.1M | https://pmc.ncbi.nlm.nih.gov/articles/PMC11100569 | unverified | unverified | yes (scRNA); NO Xenium/CosMx found |
| F10 | Radionecrosis Xenium, Neuro-Oncol 2026 | Xenium | 9 (summary only) | unverified | unverified | https://www.medrxiv.org/content/10.1101/2025.09.25.25336313v1.full | unverified | unverified | unverified |
| F11 | Nat Commun 2024 notch/synaptic CosMx | CosMx | 5 (summary only) | 960 | unverified | https://www.nature.com/articles/s41467-024-52167-y | unverified | unverified | unverified |

Notes
- Best second dataset: F1 GBM-Space (same platform Xenium, 8 tumours/17 sections, SpatialData plus raw Onboard bundles, so transcripts and nucleus info are available; panel only 315 and licence/myeloid labels unverified). If CosMx is acceptable and open data matters most: F6 GRIT-Atlas (CC0, 406,689 cells, annotated Seurat objects). F2 is open and Xenium but processed R objects only and myeloid labels are coarse.
- Sonpatki atlas patient count: not verifiable here (Nature page blocked; Zenodo page gives none). An older ResearchGate copy says Xenium used SNU18 and SNU25 on one slide (provisional, conflicts with 4 patients).
- Ruiz-Moreno: no Xenium or CosMx release found; GBmap is useful only as a myeloid-state reference.

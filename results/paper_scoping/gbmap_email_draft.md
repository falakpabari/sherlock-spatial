# Email DRAFT to the GBmap authors (for the owner to send; NOT sent)

## Contact route (verified on the PMC page of the paper, https://pmc.ncbi.nlm.nih.gov/articles/PMC12526130/)
- Paper: Ruiz-Moreno C, ... Stunnenberg HG. Charting the single-cell and spatial landscape of IDH-wild-type glioblastoma with GBmap. Neuro-Oncology 27(9):2281-2295 (2025), doi 10.1093/neuonc/noaf113.
- Corresponding authors with public emails: Cristian Ruiz-Moreno C.C.RuizMoreno@prinsesmaximacentrum.nl (first contact); Hendrik G. Stunnenberg H.G.Stunnenberg@prinsesmaximacentrum.nl (cc optional). Prinses Maxima Centrum, Utrecht.
- Other routes: GitHub https://github.com/ccruizm/GBmap (issues) ; CELLxGENE collection https://cellxgene.cziscience.com/collections/999f2a15-3d7e-440b-96ae-2c806799c08c (core + extended atlas, normalized counts and annotations downloadable). Finest annotation is "level-4" (detailed cell states).
- Note: row F9 of results/followup/gbm_insitu_datasets.csv cites PMC11100569 for GBmap; that PMC page is a different paper (Haley et al., Sci Adv 2024). The correct GBmap page is PMC12526130.

## Draft
To: C.C.RuizMoreno@prinsesmaximacentrum.nl
Subject: Request for a small per-cell-type expression table from GBmap (extended atlas)

Dear Dr. Ruiz-Moreno,

I am [NAME], a student at [AFFILIATION: Columbia University, Azizi Lab, MS in Computer Science] ([EMAIL]). I am working on a research project that predicts how neighbouring cell types shape the expression of glioblastoma myeloid cells, using Xenium glioblastoma data and a perturbation-style model fitted on cell-neighbourhood composition. To define myeloid-state marker genes from a reference that is independent of our Xenium data, we would like to use GBmap, which we think is the best harmonised glioblastoma reference available.

Our request is small: for the extended GBmap atlas, a table of per-cell-type trimmed means (mean over the central 50% of cells of each type) of log-normalized expression for the 348 genes of our Xenium panel (list attached as xenium_panel_348_genes.txt), grouped by your finest cell type annotation (level-4), together with the number of cells per type. If trimmed means are not easy to produce, the plain mean and the fraction of cells expressing each gene per type would also work. The full extended-atlas h5ad is 8.1 GB, and reading single genes through the CELLxGENE Census was too slow for us, so a small CSV would save us a large download; if you would rather point us to a lighter file or a recommended route, that would help just as well. Thank you very much for building and sharing GBmap, and for your time; we will cite the paper in any use.

With best regards,
[NAME]
[EMAIL]
[AFFILIATION: Columbia University, Azizi Lab, MS in Computer Science]
Attachment: xenium_panel_348_genes.txt (348 gene symbols, one per line; results/paper_scoping/xenium_panel_348_genes.txt)

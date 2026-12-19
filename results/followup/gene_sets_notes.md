# Cortex gene sets from an independent reference (followup stage A)

Source: Allen Brain Map, SEA-AD human MTG 10x snRNA-seq reference taxonomy, file `trimmed_means.csv`
(per-supertype trimmed mean of log-normalized CPM; 36,601 genes x 127 supertype columns, 23,996,905 bytes).
URL: https://allen-brain-map-cms-802451596237-us-west-2.s3.amazonaws.com/SEA-AD/trimmed_means.csv
File last-modified (HTTP header): 2025-10-06. Underlying nuclei file names carry 2022-06-07 (reference release); downloaded 2026-12-19.
Page listing the file: https://brain-map.org/consortia/sea-ad/human-mtg-10x-sea-ad
Taxonomy hierarchy used for supertype to subclass: column name prefix (24 subclasses); dend.json (483 KB, last-modified 2025-10-06) was checked and holds no marker genes.

## No published marker table was found
Searched the Allen SEA-AD MTG download page, the taxonomy page, the CCN nomenclature zip (nomenclature_table.csv: names and accessions only), dend.json
(hierarchy only), and the MapMyCells docs (SEA-AD has no marker lookup file; markers are computed at run time from a 263 MB precomputed_stats h5 that was not downloaded,
over the 50 MB limit). The closest alternative, used here and NOT a published marker list: markers computed by a fixed rule from the reference's per-supertype
expression (independent of the MERFISH data). The rule and the reference are named in scripts/followup_a_gene_sets.py.

## Rule (fixed before any new cortex model run)
Subclass mean = mean of its supertype trimmed means. Neuronal subclasses: all except Astro, Oligo, OPC, Endo, VLMC, Micro.PVM.
- focal (neuron) marker: max over neuronal subclasses minus max over the 6 non-neuronal types >= 1.0 (log2 units, 2-fold)
- other-type marker: max over the 6 non-neuronal types minus max over neuronal subclasses >= 1.0
Both-sets genes: 0 (impossible by construction, check kept). Genes in neither set: 25. Panel: 140 non-blank genes, all 140 present in the reference.

## Sizes: new vs old (old = data-driven 0.3 log2 rule on the MERFISH means, results/f_items_seaad_gene_sets.csv, neurons)
new focal 91, new other 24, neither 25. Old focal 56, old other 70, neither 14.
Contingency (rows old, columns new):

| old \ new | focal | other | neither |
|---|---|---|---|
| focal (56) | 53 | 0 | 3 |
| other (70) | 25 | 24 | 21 |
| neither (14) | 13 | 0 | 1 |

Overlap: focal and focal 53; other and other 24. 25 of the old "other" genes are reference neuronal markers (neuronal subtype genes such as PAX6, VIP, RORB, which the old rule called other because the old rule compared the focal coarse types against the other coarse types in the MERFISH means; in the reference they mark neuronal subclasses). The new other set is small (24), the panel is neuron-heavy.
Per-gene evidence (top supertypes) is in seaad_gene_sets_reference.csv. Raw table is not committed (24 MB).

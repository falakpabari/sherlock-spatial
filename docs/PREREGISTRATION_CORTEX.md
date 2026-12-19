# Preregistration: does the interaction term survive in human cortex (SEA-AD MTG MERFISH)?

Date: 2026-12-19. Written and committed before any new cortex model run. Author: Falak Pabari.

## Question
In the GBM myeloid analysis, adding pairwise products of neighbor-type fractions (on top of squares) improved held-out prediction of neighbor-induced expression changes. Does the same hold for neurons in human cortex?

## Dataset
SEA-AD middle temporal gyrus MERFISH, release 2024-12-11 (SEAAD_MTG_MERFISH.2024-12-11.h5ad): 1,887,729 cells, 140 non-blank genes, 69 sections, 27 donors, 8 coarse neighbor types
(excitatory neuron, inhibitory neuron, OPC, VLMC, astrocyte, endothelial, microglia-PVM, oligodendrocyte). Pipeline as in scripts/08_seaad.py (Delaunay neighbors capped at 100 um, log1p CP10K expression, version-1 pair labels,
supported = >= 200 cells in >= 3 donors, control = lowest 10 percent of non-focal neighbor fraction within donor x supertype strata, effect = label mean minus control mean on held-out cells, contrast r).

## Focal type
Neurons (excitatory + inhibitory). Microglia is not primary (low signal in the earlier run).

## Gene sets (fixed)
File results/followup/seaad_gene_sets_reference.csv, from commit 924cf77b4883cfbaafd7a4821746337daad73e8f (notes: results/followup/gene_sets_notes.md).
Computed by a fixed rule from the independent Allen human MTG SEA-AD snRNA-seq reference (per-supertype trimmed means; no published marker table exists for this reference, see notes), not from the MERFISH data:
focal (neuron) markers 91 genes, other-type markers 24 genes, 25 genes in neither, 0 in both. Analysis also reports all 140 genes. These replace the earlier data-driven 0.3 log2 sets (56 / 70).

## Model and controls
Ridge alpha 1.0; designs a additive, b +squares, c +squares +pairwise products of the non-focal neighbor-type fractions. Primary control: lowfrac.
Sensitivity analyses only (not decision criteria): avgcomp control, and ridge alpha 0.1.

## Holdout designs
The task text refers to "the holdout designs in step E", but that step defines none; these two are therefore the designs adopted here (ambiguity flagged for the owner).
1. Within donor: 5 spatial-block folds (5x5 tiles per section, about 20 percent held out per fold, repeats 0..4, seed 0, one seed).
2. Leave-one-donor-out (LODO) across the 27 donors: all cells of the held-out donor.

## Score and ceiling
Score = contrast r / split-half ceiling on the same held-out cells and labels. The ceiling is the fixed one from results/followup/ceiling_fix.md
(sherlock_spatial/ceiling_followup.py, commit ef90d8fdb1f515d92788db241f066d5e6bbf7807): labels need >= 200 held-out cells, 50 half-splits, Spearman-Brown.
Within donor, the five held-out blocks of a donor are stitched into one out-of-fold prediction over all labelled donor cells, and r and the ceiling are computed on those same cells; one score per donor and design.
LODO: the held-out donor is one block, same 200-cell floor and 50 half-splits, one score per donor and design. The committed ceiling used by earlier results is unchanged.

## Decision rule
The interaction term survives for cortex if both hold (neurons, all 140 genes, lowfrac, alpha 1.0):
1. LODO: gain after squares (score c minus score b, fraction of ceiling) is positive in at least 20 of 27 held-out donors.
2. Within donor: gain after squares (same quantity, pooled out-of-fold score per donor) is positive in at least 20 of 27 donors.
Criterion 2 is my choice as the within-donor analogue of criterion 1 (the owner's wording was "a within-donor criterion once the ceiling is fixed in step C"); flagged for the owner to confirm.
The decision gene set is all 140 genes; focal-marker and other-marker sets are reported as secondary breakdowns and do not enter the decision.
If either criterion fails, the interaction term does not survive for cortex.

## Reporting
For each criterion and gene set: F4 gain mean +/- sd over donors, number of donors with positive gain (of 27), per-donor values in a table, plus the additive/squares/pairs scores as fractions of the ceiling.
avgcomp and alpha 0.1 reported as sensitivity analyses. No threshold or gene set is changed after the run; deviations are listed.

## Disclosure
- The earlier exploratory neuron run (scripts/08_seaad.py, data-driven 56 / 70 gene sets) was seen before this preregistration: within-donor additive 1.185 of ceiling (above 1), within-donor gain -0.0099 +/- 0.0171 (positive in 6 of 27), LODO gain +0.0139 +/- 0.0142 (positive in 23 of 27). This is therefore not a clean confirmatory test.
- The 20-of-27 threshold was set after seeing 23 of 27 in LODO; it is not independent of what was seen.
- The new gene sets come from an independent reference, but the rule that defines them (1.0 log2 difference) was fixed by me and the resulting set sizes (91 / 24) were seen before this document was finalised; the ceiling fix was designed after seeing the fractions above 1.
- The within-donor criterion is new (pooled out-of-fold scoring) and the earlier within-donor result (6 of 27 positive) used the old per-fold ceiling, so it is not directly comparable.

## Outcome (2026-12-19)

The within-donor criterion (criterion 2) rested on a scoring design, stitching the five held-out blocks of a donor into one out-of-fold prediction per cell, that was later shown to leak. In a control with the expression rows permuted among the cells of each donor (so no real signal can exist), that scoring still gave r of 0.37, 0.40 and 0.60 for the additive, +squares and +squares+pairs models and a "gain after squares" of +0.20 in all 27 donors; per-fold scoring and leave-one-donor-out gave about 0. The stage D verdict that the interaction term survives for cortex is therefore withdrawn. The within-donor scoring in this preregistration was also designed after seeing the earlier within-donor result.

Leave-one-donor-out is not affected by the leak. It gave a gain after squares of +0.0141 in 23 of 27 donors. Adding pairwise product columns that were row-shuffled across cells gave +0.0041 in 25 of 27 donors, so the net gain over the shuffled control is about +0.010. This is exploratory and is not called confirmed; see results/cortex_exploratory.md and results/gain_with_shuffled_control.csv.

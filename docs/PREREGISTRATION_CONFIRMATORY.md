# Preregistration (confirmatory): does the interaction term survive in a second human cortex dataset (Zenodo 16703438, Xenium, AD and Braak 0/III donors)?

Date: 2026-12-19. Written and committed before any model was fitted to this dataset. Author: Falak Pabari. The commit hash of this file is recorded in results/confirmatory/RESULT.md (a file cannot contain its own hash).

## Question
Same as docs/PREREGISTRATION_CORTEX.md: does adding pairwise products of neighbor-type fractions (on top of squares) improve held-out prediction of neighbor-induced expression changes in neurons? The SEA-AD MTG MERFISH run was exploratory (net gain about +0.010 over a shuffled-columns control, leave-one-donor-out); this is the independent test on a different dataset, platform, region set and gene panel.

## Dataset
Zenodo record 16703438 (CC BY 4.0): processed_xenium_slides.h5ad (md5 8f96dcd7211d073e60998a4170c36a8e), Xenium human cortex, 4 slides, 8 donors, regions BA9 (prefrontal) and BA17 (primary visual). 1,032,994 cells, 366 genes (266 predesigned brain panel + custom 100). Inspection: results/paper_scoping/zenodo_16703438_inspection.md.
- Sections used: BA9 and BA17 only (16 sections, 983,730 cells). The 6 BA18 sections (49,264 cells) are excluded because they are not in the record's Xenium_Metadata.xlsx and were not part of the brief. A donor's held-out unit is the whole donor: its BA9 and BA17 sections together.
- Donors and Braak stage (Xenium_Metadata.xlsx): 85 = 0, 90 = 0, 302 = III, 304 = III, 98 = VI, 99 = VI, 192 = VI, 194 = VI. Braak strata: 0 (2 donors), III (2 donors; called "Braak III", never "controls"), VI (4 donors).
- Coordinates: obsm['spatial'], microns (median nearest-neighbour distance about 10.5 um). Graphs are built per section.

## Focal type
Neurons: obs column `celltypes`, categories starting with `Ex` (Ex1 to Ex18, excitatory) and `In` (In1 to In19, inhibitory). Neighbor types (design columns and labels), from `celltypes`: excitatory neuron (Ex*), inhibitory neuron (In*), astrocyte (Astrocytes), oligodendrocyte (Oligodendrocytes), OPC (OPC), microglia (Microglia), vascular (Endothelial + Pericytes + Vascular). `unknown` cells are not counted as neighbors of any type (as unmapped cells in SEA-AD). The design columns are the 5 non-focal types (astrocyte, oligodendrocyte, OPC, microglia, vascular), giving 5 additive + 5 square + 10 pair columns.
Caveat stated up front: the cell labels were transferred in part from a SEA-AD-trained classifier (SpatialID DNN trained on SEA-AD DLPFC) plus ingest from the authors' snRNA-seq. The gene markers below are built from the Allen reference table, not from expression in this dataset, so the labels do not touch the expression values the markers are built from; but the labels themselves are not independent of SEA-AD.

## Gene sets (fixed, committed with this file)
results/gene_sets_confirmatory_zenodo16703438.csv, produced by scripts/gene_sets_confirmatory_zenodo16703438.py (same rule code as scripts/gene_sets_reference.py) from the Allen SEA-AD MTG trimmed_means.csv (sha256 e6355e0ed385a5b75a7fae15d80a0d1e6dbec5dec21c881d86f019cbd8d5e6d0), restricted to the panel genes present in the Allen table (366 of 366; genes absent from the table would be excluded). Focal = the 18 neuronal subclasses, other-type = Astro, Oligo, OPC, Endo, VLMC, Micro.PVM.
- Rule A (max neuronal subclass mean minus max non-neuronal mean >= 1.0 log2): focal 183, other 83, neither 100.
- Rule B (top 10 per type by trimmed-mean difference, opposite-side contrast): focal 68, other 53, neither 245.
Stop rule (either side under 15 genes) not triggered. The primary analysis uses all 366 panel genes; the A and B focal and other subsets are secondary.

## Model, graph, labels, ridge
- Graph: Delaunay triangulation per section on all cells, edges longer than 100 um removed. Rule: the SEA-AD run used Delaunay with edges over 100 um removed, in microns (no documented tuning); the same value in the same unit is used here. In this dataset the median neighbour distance is about 10 um, so the cap removes only hull and tissue-gap artefacts.
- Expression: AMENDED before any model was fitted (first version said layers['counts']; the prepare step found layers['counts'] identical to X and already log1p-normalised, not raw counts): counts are recovered from X as expm1(X) divided by the cell's smallest non-zero value (integer to 1e-2, asserted), then log1p(CP10K over the 366 genes), converted to log2. Same quantity as the SEA-AD run (log1p CP10K over the panel genes, log2).
- Neighbor fractions: counts of labelled neighbors by type, divided by the total labelled neighbors (all 7 types); focal cells with no labelled neighbor are dropped; sections with under 100 neurons skipped. Design columns = the 5 non-focal fractions Fn.
- Labels: version-1 pair labels as in scripts/08_seaad.py (the two most abundant non-focal types with fraction >= 0.10 among neighbors; supported = >= 200 cells in >= 3 donors). Controls (NTC): primary `lowfrac` = lowest 10 percent of the non-focal fraction sum within donor x `celltypes` strata (strata with under 20 cells have no controls); secondary `avgcomp` = closest 10 percent to the donor mean composition.
- Models: ridge, intercept unpenalised, alpha 1.0 primary (0.1 secondary); designs a additive, b +squares, c +squares+pairs; shuffled control c_shuf = c with the pair columns row-shuffled among the cells of each donor (training and test cells alike), so it carries no real interaction.
- Within donor: 5 block folds (5x5 tiles per section, 20 percent held out, repeats 0..4, seed 0) as in the SEA-AD run; label floor 30 cells per label in a fold.

## Score and ceiling
Score = contrast r (per-gene mean over labels removed) divided by the ceiling. Ceiling code: sherlock_spatial/models.py `ceiling_bound(rho) = sqrt(2 rho / (1 + rho))` (square root of the Spearman-Brown reliability; rho = mean split-half r over 50 random half-splits). spatialkit from branch spatialkit-unify is NOT on origin/paper, so it is not used; spatialkit/holdout.py (block holdouts, on origin/paper) is used for the folds. Floors: LODO labels need >= 200 held-out cells; within donor the pooled ceiling uses >= 200 pooled out-of-fold cells (50 half-splits).
- LODO (primary): all cells of the held-out donor (BA9 and BA17), model trained on the other 7 donors; one score per donor and design.
- Within donor: per-fold prediction scored on the fold's labels (30-cell floor) divided by the pooled ceiling of that donor (stitched out-of-fold cells); fold scores averaged per donor.
- Gain after squares = score(c) minus score(b), in fraction of ceiling. Shuffled gain = score(c_shuf) minus score(b). Net = gain minus shuffled gain, per donor.
- Permuted-expression null (within donor, and also run for LODO as a reported check): expression rows permuted among the cells of each donor, everything else unchanged. Adoption rule for the within-donor design: null gain after squares not positive beyond +0.005 and |null r| under 0.02 for each model, mean over donors; applied and reported.

## Decision rule (single pass/fail)
Primary configuration: all 366 genes, lowfrac, alpha 1.0, leave-one-donor-out, 8 donors.
PASS if (1) the gain after squares is positive in at least 6 of the 8 donors AND (2) the mean over donors of net (real gain minus shuffled gain) is greater than 0. Otherwise FAIL. Both pieces are reported either way. No choice (gene set, graph, control, alpha, floors, sections, donors) is changed after the run.

## Reporting (secondary items are labelled SECONDARY)
- Per-donor table: Braak, gain, shuffled gain, net, permuted-expression null gain.
- Summaries by Braak stratum (0, III, VI) and overall: mean, sd, donors positive.
- Fractions of ceiling for a, b, c (and c_shuf) per donor and mean; any fraction above 1 flagged.
- Within-donor results with the adoption-rule check (SECONDARY; if the null fails the rule the within-donor numbers are reported as not adopted).
- SECONDARY: avgcomp control; alpha 0.1; gene subsets rule A focal, A other, B focal, B other; these never enter pass/fail.

## Disclosure
- I have seen: the label vocabulary and counts, per-section and per-donor cell counts, coordinates, the Braak values, and the gene-set sizes. I have not seen any expression value or any model result for this dataset.
- The SEA-AD cortex results (exploratory: LODO gain +0.0141 in 23 of 27 donors, shuffled +0.0041 in 25 of 27, net about +0.010) were seen before this design; the 6-of-8 threshold (75 percent) is chosen to be close to the 20-of-27 used there (74 percent) and was not tuned on this dataset. Design choices copied from the SEA-AD scripts (100 um cap, 0.10 threshold, 10 percent controls) are inherited, not fitted here.
- The cell labels are not independent of SEA-AD (see above). Braak 0 and III donors are not pathology-free comparators in the same sense as SEA-AD "controls".
- Choices made here without a rule in the brief: BA18 excluded; vascular type = Endothelial + Pericytes + Vascular; strata for controls = donor x `celltypes` subtype; 5 non-focal types.
- Eight donors give a coarse test: one donor flips the count by 12.5 percentage points.

## What would change nothing
Any post hoc choice (another gene set, graph radius or kNN graph, control, alpha, floor, label threshold, including BA18, dropping or reweighting donors or sections, a different neighbor-type grouping, a different cell-type column, another ceiling) is exploratory and will be labelled exploratory; none changes the PASS/FAIL stated above. A technical crash before results exist may be fixed and rerun with the design unchanged, and this will be stated.

## Outcome (2026-12-19)
The preregistered rule was met. Gain after squares was positive in 7 of 8 donors (needed at least 6) and mean net was +0.0034 (needed above 0).
The permuted-expression null gain under leave-one-donor-out was +0.0038, against a real gain of +0.0036. Its mean null r was about 0.032, at most 0.035.
The secondary within-donor score was positive in 0 of 8 donors (mean gain -0.0045).
The effect is not distinguishable from the null.
The rule should have included the permuted-expression null as a criterion. Future rules will include it.

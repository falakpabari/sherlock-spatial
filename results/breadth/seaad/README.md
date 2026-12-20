# Breadth suite, SEA-AD MTG MERFISH (neurons, 27 donors, 69 sections, 140 genes)

Preregistration: docs/PREREGISTRATION_BREADTH.md (commit 93b2748). Gene sets: results/gene_sets_reference.csv (cortex rows; A 91 / 24, B 35 / 33). Claims: ../BREADTH.md. Deviations and clarifications: ../DEVIATIONS.md.

## Direction A (niche from cell; 4480 pipeline, DM head, R2 / Spearman-Brown reliability)
Scripts: scripts/breadth_a.py (fits), scripts/breadth_a_summary.py. RECOMPUTED here (within, LOSO, oracle, sparse survey, placebo). The within (0.3010) and LOSO (0.1966) values equal the earlier niche-project origin/cortex-neurons run; context, survey and placebo are new.
- A_summary.csv, A_per_unit.csv (per donor), sections.csv (per section: cells, focal cells, ceiling)
- A_placebo.csv (100 shuffles), A_survey_disc_counts.csv and A_per_section_disc_counts.csv (labelled cells per 100 um disc, per rate and section)
- raw/*.csv(.gz): per section and repeat

## Direction B (cell from niche; 4762 suite, r / sqrt(reliability))
REUSED, not refit: results/cortex_exploratory/{raw,null}_lowfrac_a1.0.csv (variant fold_pooled within, lodo). Script scripts/breadth_b.py. B_summary.csv, B_per_unit.csv.
Interaction genes: per-gene deltas REUSED (results/cortex_exploratory/interaction_genes_exploratory.csv); test rerun by scripts/breadth_interaction_genes.py (equal to the stored enrichment.csv).

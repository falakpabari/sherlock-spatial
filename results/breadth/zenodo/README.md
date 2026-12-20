# Breadth suite, Zenodo 16703438 Xenium cortex (neurons, 8 donors, BA9 + BA17, 16 sections, 366 genes; BA18 excluded)

Preregistration: docs/PREREGISTRATION_BREADTH.md (93b2748). Gene sets: results/gene_sets_confirmatory_zenodo16703438.csv (A 183 / 83, B 68 / 53). Claims: ../BREADTH.md. Deviations and clarifications: ../DEVIATIONS.md.

## Direction A (niche from cell; 4480 pipeline, DM head, R2 / Spearman-Brown reliability)
All NEW (no earlier direction A on this dataset). scripts/breadth_a.py, scripts/breadth_a_summary.py.
- A_summary.csv, A_per_unit.csv, sections.csv, A_placebo.csv (100 shuffles), A_survey_disc_counts.csv, A_per_section_disc_counts.csv, raw/

## Direction B (cell from niche; 4762 suite, r / sqrt(reliability))
REUSED, not refit: results/confirmatory/zenodo16703438_{raw,null}_lowfrac_a1.0.csv, re-scored under the breadth rule by scripts/breadth_b.py (B_summary.csv, B_per_unit.csv). The confirmatory PASS stands under its own rule.
Interaction genes: NEW per-gene fits (the confirmatory run stored none), scripts/breadth_interaction_genes.py (interaction_genes.csv, interaction_enrichment.csv).

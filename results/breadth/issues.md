# Issues (breadth suite, cortex datasets)

None blocking. Memory: the first LOSO launch (5 workers) pushed swap use to 2.7 GB and free disk from 2.7 to 1.7 GiB; it was stopped and restarted with 3 workers for the large-training steps (design unchanged, no result existed). Free disk stayed above 1.6 GiB.

Laptop restart: the machine restarted (about 17:30 IST, 2026-12-20; cause not established) while the SEA-AD placebo was running, after shuffle 59. The run was resumed from the saved partial file with 6 workers instead of 7; shuffles are seeded by (k, section), so the design and results do not depend on the restart.

## Time per step (laptop, wall)
| step | SEA-AD | Zenodo |
|---|---|---|
| load and build sections | 1.7 min | 0.8 min |
| within | 0.7 min | 0.2 min |
| LOSO | 2.6 min | 0.7 min |
| context features + oracle | 2.8 min | 0.9 min |
| sparse survey 10 / 3 / 1 percent | 2.2 / 2.4 / 2.7 min | 0.8 / 0.8 / 0.8 min |
| placebo, 100 shuffles | about 58 min (two segments) | 17.5 min |
| direction B re-scoring | seconds | seconds |
| interaction genes | seconds (stored deltas) | 1.6 min |

Peak RSS: main process 2.8 GiB; largest single worker 2.8 GiB (LOSO, 3 workers in parallel).

# Issues (SIMVI melanoma)

- Direction B (macrophage, and T CD8 secondary): unworkable as preregistered. No neighbour-type pair label has >= 200 focal cells in >= 3 patients, so no unit has a contrast score; claims 3 and 4 are "cannot be decided". Floors were not lowered.
- Direction A within-sample: patients 31786, 31787 and 31790 (macrophage) have too few training cells for the committed validation draw (24 of 60 within repeats have no fit set); within, loss and recovery have 8 units. T CD8: 4 within units.
- Within fraction is negative for both focal types (R2 below the held-cell mean), so the claim 1 rule (above placebo) is met without positive skill, and the claim 2 loss has no positive signal to be lost from. The rules were applied as written.
- Gene sets: fine types and the myeloid lineage both fail the 15-gene stop rule; no gene-set or enrichment analysis (not applicable).
- Processes: two runs hung at 0 percent CPU when one process opened a second fork pool after the first (within then LOSO; context then LOSO); killed and run one step per process.
- Time (laptop, 3 workers): macrophage within, LOSO, oracle, sparse survey under 1 min each, placebo about 12 min; T CD8 all steps about 9 min; direction B seconds.

# Issues (CosMx NSCLC)

- Focal type: the marker rule separates no candidate well (at most 1 rule A marker); plasmablast was chosen over endothelial on cell count after a 1 to 1 tie. Lineage retry failed (2 markers): no gene-set, enrichment or interaction-gene analysis.
- Direction B: only Lung5 and Lung9 have all three supported neighbour labels at >= 200 focal cells, so claims 3 and 4 are "cannot be decided". Floors were not lowered.
- Within-sample fraction is negative (positive in Lung12 and Lung5 only): claim 1 and claim 2 hold by the rules as written without positive skill.
- Direction B crashed twice on first launch (N9); no output was produced by the crashed runs.
- VM: about 45 min wall in one session (download, compaction, all fits). Flat-file archives, extracted files, Giotto object and compact arrays are kept in ~/ss_work/nsclc (about 19 GB) on falak-pabari-cll-cpu; its root disk had 17 GB free at the end.

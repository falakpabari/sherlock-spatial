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

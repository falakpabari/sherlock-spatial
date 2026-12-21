#!/bin/bash
# GBM breadth row, as ~/ss_work/nsclc/run_myeloid.sh (same python, same niche code copy, same step order). Resumable: breadth_a skips steps whose csv exists; placebo resumes from placebo_partial.csv; B steps skip when their output exists.
B=$HOME/ss_work/gbm_rebuild; export GBM_PATIENTS=${GBM_PATIENTS:-$B/patients} NSCLC_CACHE=$B/cache/gbm_A GBM_CACHE=$B/cache/gbm_B NICHE_DIR=$B/niche_breadth GBM_LABELS=/mnt/disks/gse311112/niche_transfer/data/source_data/source_data_files/xenium_4samples_meta.data.csv PYTHONDONTWRITEBYTECODE=1
PY=$HOME/ss_work/nsclc/venv/bin/python; cd $B/ss; LG=$B/logs/breadth; mkdir -p $LG
a() { $PY scripts/breadth_a.py gbm $1 --workers $2 > $LG/a_$1.log 2>&1 || echo "FAIL $1"; echo "end $1 $(date -u +%T)"; }
( if [ ! -f results/breadth/gbm/raw/B_null.csv ]; then OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 $PY scripts/breadth_b_gbm.py > $LG/b.log 2>&1 || echo "FAIL B"; fi
  $PY scripts/breadth_b.py gbm > $LG/b_score.log 2>&1 || echo "FAIL B score"
  for g in authors_focal authors_other A_focal A_other B_focal B_other; do $PY scripts/breadth_b.py gbm $g >> $LG/b_score_subsets.log 2>&1 || echo "FAIL B subset $g"; done
  OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 $PY scripts/breadth_interaction_genes.py gbm > $LG/ig.log 2>&1 || echo "FAIL IG"; echo "end B $(date -u +%T)" ) &
a build 1
a ctx 8
a within 10 &
a loso 5 &
wait
a oracle 5 & a survey10 5 & a survey3 5 & a survey1 5 &
wait
a placebo 30
$PY scripts/breadth_a_summary.py gbm > $LG/a_summary.log 2>&1 || echo "FAIL A summary"
echo ALL DONE $(date -u +%T)

#!/bin/bash
cd /path/to/plasmid_gfm_pilot
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
for T in t1w t2w t3w; do
  $PY scripts/eval_win_simple.py $T
done
echo SIMPLEDONE
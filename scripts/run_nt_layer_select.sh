#!/bin/bash
ROOT=/path/to/plasmid_gfm_pilot
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
cd "$ROOT"
for M in nt500 nt50; do
  for T in t1w t2w t3w; do
    OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 $PY scripts/p0_3_layer_select.py results/${M}_${T}_emb.npz data2/${T}.tsv ${M}_${T} > logs/ls_${M}_${T}.log 2>&1 &
  done
done
wait
echo NTLS_DONE

#!/bin/bash
cd /path/to/plasmid_gfm_pilot
for i in $(seq 1 240); do
  if grep -aq ADAPTER2KDONE logs/adapter2k.log 2>/dev/null; then break; fi
  sleep 30
done
export CUDA_VISIBLE_DEVICES=1
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
for T in T1 T2 T3; do
  $PY scripts/train_cnn.py data2/tasks.fasta data2/tasks.tsv $T $T 2>&1 | tail -4
done
echo CNNDONE
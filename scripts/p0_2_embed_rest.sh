#!/bin/bash
set -e
ROOT=/path/to/plasmid_gfm_pilot
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
D=$ROOT/audit/temporal
cd "$ROOT"
for T in t1w t2w t3w; do
  if [ "$T" = "t1w" ]; then continue; fi
  if [ ! -s "results/temporal_${T}_base.npz" ]; then
    echo "=== embed $T base $(date)"; $PY scripts/embed_tasks2.py "$D/${T}.fasta" "results/temporal_${T}_base.npz" 2048
  fi
done
# t1w v4/v4filt first, then t2w/t3w all models
for T in t1w t2w t3w; do
  for M in v4 v4filt; do
    NPZ="results/temporal_${T}_${M}.npz"
    if [ -s "$NPZ" ]; then continue; fi
    if [ "$M" = "v4" ]; then AD="$ROOT/lora_run4_2k"; else AD="$ROOT/lora_run4_2k_filt_s0"; fi
    echo "=== embed $T $M $(date)"
    $PY scripts/embed_tasks_lora.py "$AD" "$D/${T}.fasta" "$NPZ" 2048
  done
done
echo EMBEDRESTDONE

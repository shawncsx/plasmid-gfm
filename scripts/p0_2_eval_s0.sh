#!/bin/bash
# P0-2 temporal-holdout evaluation (2 kb, seed-0 adapters):
# frozen Genos-m, v4 unfiltered seed0, v4 genus-filtered seed0.
# Gate (gate_2000.json) passed: T1/T2/T3 have 77/62/73 eligible genera.
set -e
ROOT=/path/to/plasmid_gfm_pilot
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
D=$ROOT/audit/temporal
cd "$ROOT"

for T in t1w t2w t3w; do
  echo "=== $T frozen"
  $PY scripts/embed_tasks2.py "$D/${T}.fasta" "results/temporal_${T}_base.npz" 2048
  $PY scripts/p0_2_eval_temporal.py "results/temporal_${T}_base.npz" "$D/${T}.tsv" "temporal_${T}_base" L12 "$D/meta_plasmids.jsonl" 300

  echo "=== $T v4 unfiltered seed0"
  $PY scripts/embed_tasks_lora.py "$ROOT/lora_run4_2k" "$D/${T}.fasta" "results/temporal_${T}_v4.npz" 2048
  $PY scripts/p0_2_eval_temporal.py "results/temporal_${T}_v4.npz" "$D/${T}.tsv" "temporal_${T}_v4" L12 "$D/meta_plasmids.jsonl" 300

  echo "=== $T v4 filtered seed0"
  $PY scripts/embed_tasks_lora.py "$ROOT/lora_run4_2k_filt_s0" "$D/${T}.fasta" "results/temporal_${T}_v4filt.npz" 2048
  $PY scripts/p0_2_eval_temporal.py "results/temporal_${T}_v4filt.npz" "$D/${T}.tsv" "temporal_${T}_v4filt" L12 "$D/meta_plasmids.jsonl" 300
done
echo P02S0DONE
#!/bin/bash
# P0-2: finish remaining embeddings (T1 base already done, saved by prior run)
# then evaluate each available embedding with the parallel evaluator.
set -e
ROOT=/path/to/plasmid_gfm_pilot
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
D=$ROOT/audit/temporal
cd "$ROOT"

run_one() {
  T=$1; M=$2; NPZ=$3; AD=$4
  if [ ! -s "$NPZ" ]; then
    echo "=== embed $T $M"
    if [ "$M" = "base" ]; then
      $PY scripts/embed_tasks2.py "$D/${T}.fasta" "$NPZ" 2048
    else
      $PY scripts/embed_tasks_lora.py "$AD" "$D/${T}.fasta" "$NPZ" 2048
    fi
  else
    echo "=== reuse $NPZ"
  fi
  echo "=== eval $T $M"
  $PY scripts/p0_2_eval_temporal_torch.py "$NPZ" "$D/${T}.tsv" "temporal_${T}_${M}" L12 "$D/meta_plasmids.jsonl" 300 16
}

for T in t1w t2w t3w; do
  run_one "$T" base "results/temporal_${T}_base.npz" ""
  run_one "$T" v4 "results/temporal_${T}_v4.npz" "$ROOT/lora_run4_2k"
  run_one "$T" v4filt "results/temporal_${T}_v4filt.npz" "$ROOT/lora_run4_2k_filt_s0"
done
echo P02S0DONE

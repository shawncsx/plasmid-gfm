#!/bin/bash
ROOT=/path/to/plasmid_gfm_pilot
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
D=$ROOT/audit/temporal
cd "$ROOT"
export BATCH=32 EMB_DEVICE=cuda:0
while kill -0 3712293 2>/dev/null; do sleep 20; done
echo "SFT T3 s1 done, starting T3 embeds $(date)"
for SPEC in "t3w:lora_run4_2k:v4" "t3w:lora_run4_2k_filt_s0:v4filt"; do
  IFS=: read T AD M <<< "$SPEC"
  NPZ="results/temporal_${T}_${M}.npz"
  if [ -s "$NPZ" ]; then continue; fi
  echo "=== embed $T $M $(date)"
  $PY scripts/embed_tasks_lora_fast.py "$ROOT/$AD" "$D/${T}.fasta" "$NPZ" 2048
done
echo GPU0_T3_EMBED_DONE

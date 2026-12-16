#!/bin/bash
set -e
ROOT=/path/to/plasmid_gfm_pilot
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
D=$ROOT/audit/temporal
cd "$ROOT"
for T in t1w t2w t3w; do
  if [ "$T" = "t1w" ]; then
    LIST="v4 v4filt"
  else
    LIST="base v4 v4filt"
  fi
  for M in $LIST; do
    NPZ="results/temporal_${T}_${M}.npz"
    while [ ! -s "$NPZ" ]; do sleep 10; done
    # wait until npz size stable (file finished writing)
    S1=$(stat -c %s "$NPZ"); sleep 2; S2=$(stat -c %s "$NPZ")
    while [ "$S1" != "$S2" ]; do S1=$S2; sleep 3; S2=$(stat -c %s "$NPZ"); done
    echo "=== eval $T $M $(date)"
    $PY scripts/p0_2_eval_temporal_torch.py "$NPZ" "$D/${T}.tsv" "temporal_${T}_${M}" L12 "$D/meta_plasmids.jsonl" 300 16
  done
done
echo EVALRESTDONE

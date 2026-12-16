#!/bin/bash
# Parallel (3 CPU workers) P0-2 temporal evaluation. Usage: p0_2_eval_par.sh <worker 1|2|3>
set -e
ROOT=/path/to/plasmid_gfm_pilot
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
D=$ROOT/audit/temporal
cd "$ROOT"
THREADS=12

ev() {
  T=$1; M=$2
  NPZ="results/temporal_${T}_${M}.npz"
  while [ ! -s "$NPZ" ]; do sleep 10; done
  S1=$(stat -c %s "$NPZ"); sleep 2; S2=$(stat -c %s "$NPZ")
  while [ "$S1" != "$S2" ]; do S1=$S2; sleep 3; S2=$(stat -c %s "$NPZ"); done
  echo "=== eval $T $M $(date)"
  $PY scripts/p0_2_eval_temporal_torch.py "$NPZ" "$D/${T}.tsv" "temporal_${T}_${M}" L12 "$D/meta_plasmids.jsonl" 300 $THREADS
}

case "$1" in
  1) ev t1w v4; ev t2w v4; ev t3w v4 ;;
  2) ev t1w v4filt; ev t2w v4filt; ev t3w v4filt ;;
  3) ev t2w base; ev t3w base ;;
esac
echo "WORKER$1DONE"
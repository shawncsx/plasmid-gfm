#!/bin/bash
# P2-6: SFT at 2 kb, 3 tasks x 2 seeds. Run on two GPUs (seeds in parallel).
# Default 3000 steps, bs=8 (same recipe as 500 bp, batch reduced 16->8 for 4x
# longer sequences; if OOM lower --bs to 4).
set -e
ROOT=/path/to/plasmid_gfm_pilot
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
cd "$ROOT"

run() {  # gpu task seed
  local G=$1 T=$2 S=$3
  CUDA_VISIBLE_DEVICES=$G $PY scripts/train_clf2_w.py --task "$T" --seed "$S" \
    --steps 3000 --bs 8 --maxlen 2048 --out clf2_2k_${T}_s${S} \
    > logs/sft2k_${T}_s${S}.log 2>&1
}
for T in T1 T2 T3; do
  run 0 "$T" 0 &
  P0=$!
  run 1 "$T" 1 &
  P1=$!
  wait $P0 $P1
done
echo SFT2KDONE
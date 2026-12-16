#!/bin/bash
set -e
cd /path/to/plasmid_gfm_pilot
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
export CUDA_VISIBLE_DEVICES=1

# 等 seed1 跑完，避免两个训练抢同一张卡
for i in $(seq 1 240); do
  if grep -aq SEED1DONE logs/seed1.log 2>/dev/null; then break; fi
  sleep 30
done

$PY scripts/train_lora_v3.py --seed 0 --maxlen 2048 --steps 6000 --bs 8 --accum 4 \
  --out /path/to/plasmid_gfm_pilot/lora_run4_2k

for T in t1w t2w t3w; do
  $PY scripts/embed_tasks_lora.py lora_run4_2k data2/$T.fasta results/${T}_emb_lora4.npz 2048
  $PY scripts/eval_win.py results/${T}_emb_lora4.npz data2/$T.tsv ${T}_v4
done
echo ADAPTER2KDONE
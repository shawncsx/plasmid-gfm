#!/bin/bash
set -e
cd /path/to/plasmid_gfm_pilot
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
export CUDA_VISIBLE_DEVICES=1

for i in $(seq 1 200); do
  if grep -aq DNADONE logs/dna.log 2>/dev/null; then break; fi
  sleep 30
done

$PY scripts/train_lora_v3.py --seed 1 --maxlen 2048 --steps 6000 --bs 8 --accum 4 \
  --out /path/to/plasmid_gfm_pilot/lora_run4_2k_s1
for T in t1w t2w t3w; do
  $PY scripts/embed_tasks_lora.py lora_run4_2k_s1 data2/$T.fasta results/${T}_emb_lora4s1.npz 2048
  $PY scripts/eval_win.py results/${T}_emb_lora4s1.npz data2/$T.tsv ${T}_v4s1
done
echo V4SEED1DONE
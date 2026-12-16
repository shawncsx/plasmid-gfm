#!/bin/bash
set -e
cd /path/to/plasmid_gfm_pilot
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
export CUDA_VISIBLE_DEVICES=1

for T in T1 T2; do
  TAG=$(echo $T | tr 'A-Z' 'a-z')w
  $PY scripts/build_win2k.py $T $TAG
  $PY scripts/embed_tasks2.py data2/$TAG.fasta results/${TAG}_emb.npz 2048
  $PY scripts/eval_win.py results/${TAG}_emb.npz data2/$TAG.tsv ${TAG}_base
  $PY scripts/embed_tasks_lora.py lora_run3 data2/$TAG.fasta results/${TAG}_emb_lora3.npz 2048
  $PY scripts/eval_win.py results/${TAG}_emb_lora3.npz data2/$TAG.tsv ${TAG}_v3
done
echo ALLDONE
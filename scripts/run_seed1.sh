#!/bin/bash
set -e
cd /path/to/plasmid_gfm_pilot
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
export CUDA_VISIBLE_DEVICES=1

$PY scripts/train_lora_v3.py --seed 1 --steps 15000 --bs 8 --out /path/to/plasmid_gfm_pilot/lora_run3_s1
$PY scripts/embed_tasks_lora.py lora_run3_s1 data2/tasks.fasta results/task_emb_lora3_s1.npz 1024
$PY scripts/eval_hold7.py results/task_emb_lora3_s1.npz results/lora3s1_hold7.json
echo SEED1DONE
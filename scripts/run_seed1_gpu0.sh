#!/bin/bash
# v1 + v2 seed 1 at 500 bp on GPU0 (idle since 12:03).
cd /path/to/plasmid_gfm_pilot
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
export CUDA_VISIBLE_DEVICES=0
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4

idle=0
while [ $idle -lt 5 ]; do
  mem=$(nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits -i 0)
  if [ "$mem" -lt 3000 ]; then idle=$((idle+1)); else idle=0; fi
  sleep 10
done
echo "GPU0 FREE $(date +%T)"

$PY scripts/train_lora.py --seed 1 --steps 8000 --bs 4 --accum 8 \
  --out /path/to/plasmid_gfm_pilot/lora_run1_s1 > logs/lora_run1_s1.log 2>&1
$PY scripts/embed_tasks_lora.py lora_run1_s1 data2/tasks.fasta results/task_emb_lora1s1.npz 1024 > logs/emb_lora1s1.log 2>&1
$PY scripts/eval_hold7.py results/task_emb_lora1s1.npz results/lora1s1_hold7.json > logs/eval_hold7_v1s1.log 2>&1
echo "V1 SEED1 DONE $(date +%T)"

$PY scripts/train_lora_v2.py --seed 1 \
  --out /path/to/plasmid_gfm_pilot/lora_run2_s1 > logs/lora_run2_s1.log 2>&1
$PY scripts/embed_tasks_lora.py lora_run2_s1 data2/tasks.fasta results/task_emb_lora2s1.npz 1024 > logs/emb_lora2s1.log 2>&1
$PY scripts/eval_hold7.py results/task_emb_lora2s1.npz results/lora2s1_hold7.json > logs/eval_hold7_v2s1.log 2>&1
echo "V1V2 SEED1 DONE $(date +%T)"
echo V1V2SEED1DONE
#!/bin/bash
cd /path/to/plasmid_gfm_pilot
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
# wait for T3 seed0 SFT to exit
while kill -0 3645870 2>/dev/null; do sleep 15; done
echo "=== P1-4 GENERanno start $(date)" > logs/gpu0_queue.log
bash scripts/p1_4_generanno.sh >> logs/p1_4_generanno.log 2>&1
echo "=== P1-4 done $(date)" >> logs/gpu0_queue.log
env CUDA_VISIBLE_DEVICES=0 PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True $PY scripts/train_clf2_w.py --task T3 --seed 1 --steps 3000 --bs 4 --maxlen 2048 --out clf2_2k_T3_s1 > logs/sft2k_T3_s1.log 2>&1
echo "=== T3 s1 done $(date)" >> logs/gpu0_queue.log

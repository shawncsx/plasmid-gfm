#!/bin/bash
cd /path/to/plasmid_gfm_pilot
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
CUDA_VISIBLE_DEVICES=0 nohup $PY scripts/train_clf2.py --task T2 --init base --out clf2_T2_base > logs/sft_T2.log 2>&1 &
P1=$!
CUDA_VISIBLE_DEVICES=1 nohup $PY scripts/train_clf2.py --task T3 --init base --out clf2_T3_base > logs/sft_T3.log 2>&1 &
P2=$!
wait $P1 $P2
echo SFTT2T3DONE
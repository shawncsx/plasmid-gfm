#!/bin/bash
cd /path/to/plasmid_gfm_pilot
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
CUDA_VISIBLE_DEVICES=0 $PY scripts/train_clf2.py --task T1 --init base --out clf2_T1_base > logs/sft_T1.log 2>&1
echo SFTT1DONE
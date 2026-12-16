#!/bin/bash
cd /path/to/plasmid_gfm_pilot
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
export CUDA_VISIBLE_DEVICES=1
$PY scripts/train_lora_v3.py --seed 2 --maxlen 2048 --steps 40 --bs 2 --accum 8 --n_plasmids 200 --out /tmp/smoke2k 2>&1 | tail -12
#!/bin/bash
set -e
cd /path/to/plasmid_gfm_pilot
export CUDA_VISIBLE_DEVICES=1
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
echo "[layers] start $(date)"
$PY -u scripts/embed_layers.py
echo "[sweep] start $(date)"
$PY -u scripts/layer_sweep.py
echo "[done] $(date)"
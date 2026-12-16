#!/bin/bash
set -e
cd /path/to/plasmid_gfm_pilot
export CUDA_VISIBLE_DEVICES=1
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
echo "[shuffle] start $(date)"
$PY -u scripts/control_shuffle.py
echo "[embed] start $(date)"
$PY -u scripts/embed.py data/windows_shuf.fasta emb_shuf
echo "[done] $(date)"
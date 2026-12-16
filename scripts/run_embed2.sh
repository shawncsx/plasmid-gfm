#!/bin/bash
set -e
cd /path/to/plasmid_gfm_pilot
export CUDA_VISIBLE_DEVICES=1
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
echo "[embed2] start $(date)"
$PY -u scripts/embed.py data2/windows.fasta emb2
echo "[done] $(date)"
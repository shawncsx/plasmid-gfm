#!/bin/bash
set -e
cd /path/to/plasmid_gfm_pilot
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
echo "[fetch2] start $(date)"
$PY -u scripts/fetch_data2.py
echo "[done] $(date)"
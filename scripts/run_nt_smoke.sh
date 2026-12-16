#!/bin/bash
cd /path/to/plasmid_gfm_pilot
PY=/Date/user/venv_tf4/bin/python
head -n 200 data2/tasks.fasta > /tmp/nt_smoke.fasta
CUDA_VISIBLE_DEVICES=1 $PY scripts/embed_nt.py /tmp/nt_smoke.fasta results/nt50_smoke.npz 512 2>&1 | tail -20
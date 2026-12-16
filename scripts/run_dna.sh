#!/bin/bash
set -e
cd /path/to/plasmid_gfm_pilot
export CUDA_VISIBLE_DEVICES=1
PY=/Date/user/venv_tf4/bin/python
EV=/path/to/home/miniconda3/envs/transformer_env/bin/python

$PY scripts/embed_dna.py data2/t3w.fasta results/dna_t3w.npz 512 2 12
$EV scripts/eval_win.py results/dna_t3w.npz data2/t3w.tsv dna_t3w
$PY scripts/embed_dna.py data2/t1w.fasta results/dna_t1w.npz 512 2 12
$EV scripts/eval_win.py results/dna_t1w.npz data2/t1w.tsv dna_t1w
$PY scripts/embed_dna.py data2/t2w.fasta results/dna_t2w.npz 512 2 12
$EV scripts/eval_win.py results/dna_t2w.npz data2/t2w.tsv dna_t2w
$PY scripts/embed_dna.py data2/tasks.fasta results/dna_tasks.npz 512 1 12
$EV scripts/eval_bench.py results/dna_tasks.npz dnabert2_500 hold7
echo DNADONE
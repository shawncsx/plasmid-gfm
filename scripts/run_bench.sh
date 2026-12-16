#!/bin/bash
set -e
cd /path/to/plasmid_gfm_pilot
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
export CUDA_VISIBLE_DEVICES=1

# 500bp 三个任务
$PY scripts/embed_bench.py dnabert2 data2/tasks.fasta results/dna_tasks.npz 512 1
$PY scripts/eval_bench.py results/dna_tasks.npz dnabert2_500 hold7
# 2kb 三个任务（DNABERT-2 上限 512 token，2kb 拆两段各 1kb 编码后平均）
$PY scripts/embed_bench.py dnabert2 data2/t1w.fasta results/dna_t1w.npz 512 2
$PY scripts/eval_win.py results/dna_t1w.npz data2/t1w.tsv dna_t1w
$PY scripts/embed_bench.py dnabert2 data2/t2w.fasta results/dna_t2w.npz 512 2
$PY scripts/eval_win.py results/dna_t2w.npz data2/t2w.tsv dna_t2w
$PY scripts/embed_bench.py dnabert2 data2/t3w.fasta results/dna_t3w.npz 512 2
$PY scripts/eval_win.py results/dna_t3w.npz data2/t3w.tsv dna_t3w
echo BENCHDONE
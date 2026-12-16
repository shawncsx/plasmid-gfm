#!/bin/bash
cd /path/to/plasmid_gfm_pilot
PY=/Date/user/venv_tf4/bin/python
BPY=/path/to/home/miniconda3/envs/transformer_env/bin/python
export CUDA_VISIBLE_DEVICES=1

echo "== 500bp tasks embed $(date +%T)"
$PY scripts/embed_nt.py data2/tasks.fasta results/nt50_task_emb.npz 512 > logs/nt50_500.log 2>&1
tail -2 logs/nt50_500.log
echo "== eval 500bp $(date +%T)"
$BPY scripts/eval_bench.py results/nt50_task_emb.npz nt50 both >> logs/nt50_500.log 2>&1

echo "== 2kb tasks embed $(date +%T)"
for T in t1w t2w t3w; do
  $PY scripts/embed_nt.py data2/$T.fasta results/nt50_${T}_emb.npz 1024 > logs/nt50_${T}.log 2>&1
  tail -1 logs/nt50_${T}.log
done
echo "== eval 2kb $(date +%T)"
for T in t1w t2w t3w; do
  $BPY scripts/eval_win.py results/nt50_${T}_emb.npz data2/${T}.tsv nt50_${T}_base >> logs/nt50_2k.log 2>&1
  tail -2 logs/nt50_2k.log
done
echo NT50ALLDONE
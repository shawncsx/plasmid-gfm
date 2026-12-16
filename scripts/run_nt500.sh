#!/bin/bash
# Wait for nt500 download, then embed 500bp tasks and 2kb tasks on GPU1 (runs alongside ctrl training).
cd /path/to/plasmid_gfm_pilot
PY=/Date/user/venv_tf4/bin/python
BPY=/path/to/home/miniconda3/envs/transformer_env/bin/python
export CUDA_VISIBLE_DEVICES=1
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4

while pgrep -f "nt500/pytorch_model.bin" > /dev/null; do sleep 30; done
sz=$(stat -c %s /Date/user/models/nt500/pytorch_model.bin 2>/dev/null || echo 0)
echo "DL finished size=$sz $(date +%T)"
if [ "$sz" -lt 1500000000 ]; then echo BAD_SIZE_EXIT; exit 1; fi

echo "== 500bp $(date +%T)"
$PY scripts/embed_nt500.py data2/tasks.fasta results/nt500_task_emb.npz 512 > logs/nt500_500.log 2>&1
$BPY scripts/eval_bench.py results/nt500_task_emb.npz nt500 both >> logs/nt500_500.log 2>&1

echo "== 2kb $(date +%T)"
for T in t1w t2w t3w; do
  $PY scripts/embed_nt500.py data2/$T.fasta results/nt500_${T}_emb.npz 1024 > logs/nt500_${T}.log 2>&1
  $BPY scripts/eval_win.py results/nt500_${T}_emb.npz data2/$T.tsv nt500_${T}_base >> logs/nt500_2k.log 2>&1
done
echo NT500ALLDONE
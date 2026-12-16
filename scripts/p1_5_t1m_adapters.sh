#!/bin/bash
# P1-5 T1m adapter embeddings+evaluation on physical GPU1 once P0-2 GPU1 embeddings finish.
set -e
ROOT=/path/to/plasmid_gfm_pilot
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
cd "$ROOT"
while [ ! -s results/temporal_t2w_v4filt.npz ]; do sleep 20; done
sleep 5
export CUDA_VISIBLE_DEVICES=1
export BATCH=32
export EMB_DEVICE=cuda:0
for PAIR in "lora_run4_2k v4" "lora_run4_2k_s1 v4_s1" "lora_run4_2k_filt_s0 v4filt" "lora_run4_2k_filt_s1 v4filt_s1"; do
  set -- $PAIR
  AD=$ROOT/$1; TAG=$2
  $PY scripts/embed_tasks_lora_fast.py "$AD" audit/t1m_2k.fasta "results/t1m_emb_${TAG}.npz" 2048
  $PY scripts/eval_win.py "results/t1m_emb_${TAG}.npz" audit/t1m_2k.tsv "t1m_${TAG}"
done
echo T1MADAPTERSDONE
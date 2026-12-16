#!/bin/bash
# P1-5 step 3: evaluate frozen / v4 unfiltered / v4 genus-filtered adapters on
# the mobileOG-rebuilt T1 2 kb task (fixed 27/7 split).
set -e
ROOT=/path/to/plasmid_gfm_pilot
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
cd "$ROOT"

$PY scripts/embed_tasks2.py audit/t1m_2k.fasta results/t1m_emb_base.npz 2048
$PY scripts/eval_win.py results/t1m_emb_base.npz audit/t1m_2k.tsv t1m_base
for S in 0 1; do
  if [ "$S" = "0" ]; then SFX=""; AD=$ROOT/lora_run4_2k; FD=$ROOT/lora_run4_2k_filt_s0
  else SFX="_s1"; AD=$ROOT/lora_run4_2k_s1; FD=$ROOT/lora_run4_2k_filt_s1; fi
  $PY scripts/embed_tasks_lora.py "$AD" audit/t1m_2k.fasta results/t1m_emb_v4${SFX}.npz 2048
  $PY scripts/eval_win.py results/t1m_emb_v4${SFX}.npz audit/t1m_2k.tsv t1m_v4${SFX}
  $PY scripts/embed_tasks_lora.py "$FD" audit/t1m_2k.fasta results/t1m_emb_v4filt${SFX}.npz 2048
  $PY scripts/eval_win.py results/t1m_emb_v4filt${SFX}.npz audit/t1m_2k.tsv t1m_v4filt${SFX}
done
echo T1MDONE
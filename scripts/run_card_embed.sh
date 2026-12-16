#!/bin/bash
cd /path/to/plasmid_gfm_pilot
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
export CUDA_VISIBLE_DEVICES=1
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
for T in t2c t3c; do
  $PY scripts/embed_tasks2.py data2/$T.fasta results/${T}_emb.npz 2048 > logs/card_emb_frozen_${T}.log 2>&1
  $PY scripts/eval_win.py results/${T}_emb.npz data2/$T.tsv ${T}_base >> logs/card_eval.log 2>&1
  $PY scripts/eval_lgout_w.py results/${T}_emb.npz data2/$T.tsv ${T}_base >> logs/card_lgout.log 2>&1
done
for A in lora_run4_2k lora_run4_2k_filt_s0; do
  if [ "$A" = "lora_run4_2k" ]; then SFX="lora4"; else SFX="lora4filt"; fi
  for T in t2c t3c; do
    $PY scripts/embed_tasks_lora.py $A data2/$T.fasta results/${T}_emb_${SFX}.npz 2048 > logs/card_emb_${SFX}_${T}.log 2>&1
    $PY scripts/eval_win.py results/${T}_emb_${SFX}.npz data2/$T.tsv ${T}_${SFX} >> logs/card_eval.log 2>&1
    $PY scripts/eval_lgout_w.py results/${T}_emb_${SFX}.npz data2/$T.tsv ${T}_${SFX} >> logs/card_lgout.log 2>&1
  done
done
echo CARDEMBDONE
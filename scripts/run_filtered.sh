#!/bin/bash
# 严格零样本变体：训练语料剔除 7 个留出属的质粒（--exclude_genera），2kb v4 同目标，两种子并发。
cd /path/to/plasmid_gfm_pilot
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
export CUDA_VISIBLE_DEVICES=1
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
HOLD="Klebsiella,Staphylococcus,Enterococcus,Levilactobacillus,Acinetobacter,Escherichia,Borreliella"

$PY scripts/train_lora_v3.py --seed 0 --maxlen 2048 --steps 6000 --bs 8 --accum 4 \
  --exclude_genera "$HOLD" --out /path/to/plasmid_gfm_pilot/lora_run4_2k_filt_s0 > logs/filt_s0.log 2>&1 &
P0=$!
$PY scripts/train_lora_v3.py --seed 1 --maxlen 2048 --steps 6000 --bs 8 --accum 4 \
  --exclude_genera "$HOLD" --out /path/to/plasmid_gfm_pilot/lora_run4_2k_filt_s1 > logs/filt_s1.log 2>&1 &
P1=$!
wait $P0 $P1
echo TRAINFILTDONE

for s in 0 1; do
  if [ "$s" = "0" ]; then SFX=""; else SFX="_s1"; fi
  for T in t1w t2w t3w; do
    $PY scripts/embed_tasks_lora.py lora_run4_2k_filt_s$s data2/$T.fasta results/${T}_emb_lora4filt${SFX}.npz 2048 > logs/filt_emb_${T}${SFX}.log 2>&1
    $PY scripts/eval_win.py results/${T}_emb_lora4filt${SFX}.npz data2/$T.tsv ${T}_v4filt${SFX} >> logs/filt_eval.log 2>&1
  done
done

# 宽口径 2kb 留一属
for s in 0 1; do
  if [ "$s" = "0" ]; then SFX=""; else SFX="_s1"; fi
  for T in t1w t2w t3w; do
    $PY scripts/eval_lgout_w.py results/${T}_emb_lora4filt${SFX}.npz data2/$T.tsv ${T}_v4filt${SFX} >> logs/filt_lgout.log 2>&1
  done
done
echo FILTALLDONE
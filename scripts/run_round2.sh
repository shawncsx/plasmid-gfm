#!/bin/bash
# Round 2: size-matched random-subset control (v4) + v1/v2 seed1 (500bp).
cd /path/to/plasmid_gfm_pilot
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
export CUDA_VISIBLE_DEVICES=1
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4

# wait until GPU1 is idle-ish (mem < 3000 MiB for 5 consecutive checks)
idle=0
while [ $idle -lt 5 ]; do
  mem=$(nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits -i 1)
  if [ "$mem" -lt 3000 ]; then idle=$((idle+1)); else idle=0; fi
  sleep 20
done
echo "GPU1 free $(date +%T)"

# ---- 1) corpus-size control: random 701 plasmids (fixed subset seed 42), 2 seeds concurrent
$PY scripts/train_lora_v3.py --seed 0 --maxlen 2048 --steps 6000 --bs 8 --accum 4 \
  --random_subset_n 701 --random_subset_seed 42 \
  --out /path/to/plasmid_gfm_pilot/lora_run4_2k_ctrl_s0 > logs/ctrl_s0.log 2>&1 &
P0=$!
$PY scripts/train_lora_v3.py --seed 1 --maxlen 2048 --steps 6000 --bs 8 --accum 4 \
  --random_subset_n 701 --random_subset_seed 42 \
  --out /path/to/plasmid_gfm_pilot/lora_run4_2k_ctrl_s1 > logs/ctrl_s1.log 2>&1 &
P1=$!
wait $P0 $P1
echo "CTRL TRAIN DONE $(date +%T)"

for s in 0 1; do
  if [ "$s" = "0" ]; then SFX=""; else SFX="_s1"; fi
  for T in t1w t2w t3w; do
    $PY scripts/embed_tasks_lora.py lora_run4_2k_ctrl_s$s data2/$T.fasta results/${T}_emb_lora4ctrl${SFX}.npz 2048 > logs/ctrl_emb_${T}${SFX}.log 2>&1
    $PY scripts/eval_win.py results/${T}_emb_lora4ctrl${SFX}.npz data2/$T.tsv ${T}_v4ctrl${SFX} >> logs/ctrl_eval.log 2>&1
    $PY scripts/eval_lgout_w.py results/${T}_emb_lora4ctrl${SFX}.npz data2/$T.tsv ${T}_v4ctrl${SFX} >> logs/ctrl_lgout.log 2>&1
  done
done
echo "CTRL ALL DONE $(date +%T)"

# ---- 2) v1 / v2 seed 1 at 500 bp
$PY scripts/train_lora.py --seed 1 --steps 8000 --bs 4 --accum 8 \
  --out /path/to/plasmid_gfm_pilot/lora_run1_s1 > logs/lora_run1_s1.log 2>&1
$PY scripts/embed_tasks_lora.py lora_run1_s1 data2/tasks.fasta results/task_emb_lora1s1.npz 1024 > logs/emb_lora1s1.log 2>&1
$PY scripts/eval_hold7.py results/task_emb_lora1s1.npz results/lora1s1_hold7.json > logs/eval_hold7_v1s1.log 2>&1
echo "V1 SEED1 DONE $(date +%T)"

$PY scripts/train_lora_v2.py --seed 1 \
  --out /path/to/plasmid_gfm_pilot/lora_run2_s1 > logs/lora_run2_s1.log 2>&1
$PY scripts/embed_tasks_lora.py lora_run2_s1 data2/tasks.fasta results/task_emb_lora2s1.npz 1024 > logs/emb_lora2s1.log 2>&1
$PY scripts/eval_hold7.py results/task_emb_lora2s1.npz results/lora2s1_hold7.json > logs/eval_hold7_v2s1.log 2>&1
echo "V1V2 SEED1 DONE $(date +%T)"
echo ROUND2DONE
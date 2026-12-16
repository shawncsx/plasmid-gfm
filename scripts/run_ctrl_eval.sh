#!/bin/bash
# Wait for the two control-training processes to exit, then embed + evaluate them on GPU1.
cd /path/to/plasmid_gfm_pilot
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
export CUDA_VISIBLE_DEVICES=1
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4

while pgrep -f "lora_run4_2k_ctrl_s" > /dev/null; do sleep 30; done
echo "CTRL TRAIN GONE $(date +%T)"

for s in 0 1; do
  if [ "$s" = "0" ]; then SFX=""; else SFX="_s1"; fi
  for T in t1w t2w t3w; do
    $PY scripts/embed_tasks_lora.py lora_run4_2k_ctrl_s$s data2/$T.fasta results/${T}_emb_lora4ctrl${SFX}.npz 2048 > logs/ctrl_emb_${T}${SFX}.log 2>&1
    $PY scripts/eval_win.py results/${T}_emb_lora4ctrl${SFX}.npz data2/$T.tsv ${T}_v4ctrl${SFX} >> logs/ctrl_eval.log 2>&1
    $PY scripts/eval_lgout_w.py results/${T}_emb_lora4ctrl${SFX}.npz data2/$T.tsv ${T}_v4ctrl${SFX} >> logs/ctrl_lgout.log 2>&1
  done
done
echo "CTRL ALL DONE $(date +%T)"
echo CTRLEVALDONE
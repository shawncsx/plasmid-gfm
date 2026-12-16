#!/bin/bash
cd /path/to/plasmid_gfm_pilot || exit 1
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
export CUDA_VISIBLE_DEVICES=1
for task in T3 T1 T2; do
  for init in base lora_run2; do
    echo "=== $task $init ==="
    $PY -u scripts/train_clf.py --task $task --init $init --steps 1500
  done
done
echo ALLDONE
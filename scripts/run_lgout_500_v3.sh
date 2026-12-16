#!/bin/bash
cd /path/to/plasmid_gfm_pilot
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
export OMP_NUM_THREADS=3 MKL_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3

pkill -9 -f 'scripts/eval_lgout.py' 2>/dev/null
sleep 1
mkdir -p logs/lg500
rm -f logs/lg500/*.log

run() { $PY scripts/eval_lgout_1task.py "$1" "$2" "results/$3" > "logs/lg500/$3.log" 2>&1; }

run results/task_emb_lora3.npz    T1 lgout500_v3_T1.json &
run results/task_emb_lora3.npz    T2 lgout500_v3_T2.json &
run results/task_emb_lora3.npz    T3 lgout500_v3_T3.json &
run results/task_emb_lora3_s1.npz T1 lgout500_v3s1_T1.json &
run results/task_emb_lora3_s1.npz T2 lgout500_v3s1_T2.json &
run results/task_emb_lora3_s1.npz T3 lgout500_v3s1_T3.json &
run results/task_emb.npz          T1 lgout500_base_T1.json &
wait
echo L500DONE
#!/bin/bash
# 并行跑 2kb 三任务 × {冻结, v3, v4, v4s1} 的留一属 + 500bp v3/v3s1 的 34 属口径
cd /path/to/plasmid_gfm_pilot
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
export OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2

sleep 1

cat > /tmp/lg_jobs.txt <<EOF
results/t1w_emb.npz data2/t1w.tsv t1w_2k
results/t2w_emb.npz data2/t2w.tsv t2w_2k
results/t3w_emb.npz data2/t3w.tsv t3w_2k
results/t1w_emb_lora3.npz data2/t1w.tsv t1w_v3
results/t2w_emb_lora3.npz data2/t2w.tsv t2w_v3
results/t3w_emb_lora3.npz data2/t3w.tsv t3w_v3
results/t1w_emb_lora4.npz data2/t1w.tsv t1w_v4
results/t2w_emb_lora4.npz data2/t2w.tsv t2w_v4
results/t3w_emb_lora4.npz data2/t3w.tsv t3w_v4
results/t1w_emb_lora4s1.npz data2/t1w.tsv t1w_v4s1
results/t2w_emb_lora4s1.npz data2/t2w.tsv t2w_v4s1
results/t3w_emb_lora4s1.npz data2/t3w.tsv t3w_v4s1
EOF

cat /tmp/lg_jobs.txt | xargs -P 12 -L 1 bash -c "$PY scripts/eval_lgout_w.py \$0 \$1 \$2 >> logs/lgout_w_par.log 2>&1"
$PY scripts/eval_lgout.py results/task_emb_lora3.npz results/lgout_v3_500.json >> logs/lgout_w_par.log 2>&1
$PY scripts/eval_lgout.py results/task_emb_lora3_s1.npz results/lgout_v3s1_500.json >> logs/lgout_w_par.log 2>&1
echo ALLDONE >> logs/lgout_w_par.log
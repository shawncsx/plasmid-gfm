#!/bin/bash
cd /path/to/plasmid_gfm_pilot
grep -al lora scripts/*.py | head
echo ---
cat run_v4_seed2.sh
echo ---
/path/to/home/miniconda3/envs/transformer_env/bin/python - <<'EOF'
import numpy as np
z = np.load('results/t1w_emb_lora4.npz')
print(list(z.keys()), z['L12'].shape)
EOF
echo ---
grep -n "adapter\|sys.argv" scripts/embed_tasks2.py | head
ls -la results/t1w_emb_lora4.npz results/t3w_emb_lora4.npz
ls -d lora_run* 2>/dev/null
cat run_2k_adapter.sh 2>/dev/null | head -30
cat run_2k.sh 2>/dev/null | head -40
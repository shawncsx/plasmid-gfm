#!/bin/bash
# P0-3: re-run DNABERT-2 2 kb baseline in ONE pass (no 2-chunk averaging).
# Feasibility check (check_dna_len.py): 2 kb windows tokenize to <=467 BPE
# tokens in all five tasks (max 512), frac>512 = 0.0.
set -e
ROOT=/path/to/plasmid_gfm_pilot
PY_TF4=/Date/user/venv_tf4/bin/python
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
cd "$ROOT"

for T in t1w t2w t3w; do
  echo "=== embed DNABERT-2 single-pass $T"
  $PY_TF4 scripts/embed_dna.py data2/${T}.fasta results/dna2k_${T}.npz 512 1 6,12
done

for T in t1w t2w t3w; do
  echo "=== hold7 eval $T"
  $PY scripts/eval_win.py results/dna2k_${T}.npz data2/${T}.tsv dna2k_${T}
  echo "=== wide leave-genus-out $T (L12)"
  $PY scripts/eval_lgout_w.py results/dna2k_${T}.npz data2/${T}.tsv dna2k_${T} L12
  echo "=== layer selection audit $T"
  $PY scripts/p0_3_layer_select.py results/dna2k_${T}.npz data2/${T}.tsv dna2k_${T}
done
echo DNA2KDONE
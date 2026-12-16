#!/bin/bash
set -e
ROOT=/path/to/plasmid_gfm_pilot
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
PYEMB=/Date/user/venv_tf4/bin/python
cd "$ROOT"
for T in t2w t3w; do
  echo "=== embed GENERanno $T"
  $PYEMB scripts/embed_generanno.py data2/${T}.fasta results/generanno_${T}.npz --maxlen 2048 --layers 12,18,24,28
  echo "=== layer selection $T"
  $PY scripts/p0_3_layer_select.py results/generanno_${T}.npz data2/${T}.tsv generanno_${T}
  L=$($PY -c "import json;d=json.load(open('results/layer_select_generanno_${T}.json'));print(d['selected_by_validation']['layer'])")
  echo "selected layer $L; wide leave-genus-out"
  $PY scripts/eval_lgout_w.py results/generanno_${T}.npz data2/${T}.tsv generanno_${T} "$L"
done
echo GENERANNODONE

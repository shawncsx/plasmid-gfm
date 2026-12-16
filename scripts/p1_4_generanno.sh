#!/bin/bash
# P1-4: add GENERanno-prokaryote-0.5b-base as an active-parameter-matched
# (500M dense ~ Genos-m ~0.34B active) prokaryote-specific baseline.
# NT-v3 650M needs gated HF approval; Evo2-7b needs the evo2 package — this
# runs the ungated, transformers-native GENERanno baseline instead.
#
# NOTE: the model's custom modeling_generanno.py calls
# ROPE_INIT_FUNCTIONS["default"], which exists in transformers 4.46 but was
# removed in the main env's transformers 5.x. Embeddings therefore run in
# /Date/user/venv_tf4 (transformers 4.46.3); layer selection and probes
# still run in the main env.
set -e
ROOT=/path/to/plasmid_gfm_pilot
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
PYEMB=/Date/user/venv_tf4/bin/python
MODEL=/Date/user/models/generanno_prokaryote_0.5b_base
export HF_ENDPOINT=https://hf-mirror.com
cd "$ROOT"

if [ ! -f "$MODEL/config.json" ]; then
  echo "=== downloading GENERanno to $MODEL"
  $PY - <<'PYEOF'
from huggingface_hub import snapshot_download
p = snapshot_download("GenerTeam/GENERanno-prokaryote-0.5b-base",
                      local_dir="/Date/user/models/generanno_prokaryote_0.5b_base")
print("downloaded", p)
PYEOF
fi

for T in t1w t2w t3w; do
  echo "=== embed GENERanno $T"
  $PYEMB scripts/embed_generanno.py data2/${T}.fasta results/generanno_${T}.npz --maxlen 2048 --layers 12,18,24,28
  echo "=== layer selection $T"
  $PY scripts/p0_3_layer_select.py results/generanno_${T}.npz data2/${T}.tsv generanno_${T}
  L=$($PY -c "import json;d=json.load(open('results/layer_select_generanno_${T}.json'));print(d['selected_by_validation']['layer'])")
  echo "selected layer $L; wide leave-genus-out"
  $PY scripts/eval_lgout_w.py results/generanno_${T}.npz data2/${T}.tsv generanno_${T} "$L"
  $PY scripts/eval_lgout_w.py results/generanno_${T}.npz data2/${T}.tsv generanno_${T}_fixedL12 L12
done
echo GENERANNODONE
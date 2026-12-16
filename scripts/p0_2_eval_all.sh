#!/bin/bash
# P0-2 step 5: conditional evaluation. Run only if gate_<W>.json reports >0
# eligible genera for at least one task; otherwise the structural finding
# (no eligible newly-released genus) is reported and nothing is embedded.
set -e
ROOT=/path/to/plasmid_gfm_pilot
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
W=${1:-2000}
if [ "$W" = "2000" ]; then SUF=w; else SUF=""; fi
D=$ROOT/audit/temporal
cd "$ROOT"

set +e
$PY - <<PYEOF
import json, sys
g = json.load(open("$D/gate_${W}.json"))
elif_ok = any(v["n_eligible"] > 0 for v in g["tasks"].values())
print("gate", $W, {k: v["n_eligible"] for k, v in g["tasks"].items()}, "run=", elif_ok)
sys.exit(0 if elif_ok else 3)
PYEOF
OK=$?
set -e
if [ "$OK" != "0" ]; then
  echo "NO_ELIGIBLE_GENERA_AT_${W}; report structural finding and stop"
  exit 0
fi

for T in t1 t2 t3; do
  TAG=${T}${SUF}
  echo "=== $TAG frozen"
  $PY scripts/embed_tasks2.py $D/${TAG}.fasta results/temporal_${TAG}_base.npz $W
  $PY scripts/p0_2_eval_temporal.py results/temporal_${TAG}_base.npz $D/${TAG}.tsv temporal_${TAG}_base L12 $D/meta_plasmids.jsonl 300

  for S in 0 1; do
    if [ "$S" = "0" ]; then SFX=""; U=$ROOT/lora_run4_2k; F=$ROOT/lora_run4_2k_filt_s0
    else SFX="_s1"; U=$ROOT/lora_run4_2k_s1; F=$ROOT/lora_run4_2k_filt_s1; fi
    echo "=== $TAG v4 unfiltered seed $S"
    $PY scripts/embed_tasks_lora.py "$U" $D/${TAG}.fasta results/temporal_${TAG}_v4${SFX}.npz $W
    $PY scripts/p0_2_eval_temporal.py results/temporal_${TAG}_v4${SFX}.npz $D/${TAG}.tsv temporal_${TAG}_v4${SFX} L12 $D/meta_plasmids.jsonl 300
    echo "=== $TAG v4 filtered seed $S"
    $PY scripts/embed_tasks_lora.py "$F" $D/${TAG}.fasta results/temporal_${TAG}_v4filt${SFX}.npz $W
    $PY scripts/p0_2_eval_temporal.py results/temporal_${TAG}_v4filt${SFX}.npz $D/${TAG}.tsv temporal_${TAG}_v4filt${SFX} L12 $D/meta_plasmids.jsonl 300
  done
done
echo P02ALLDONE
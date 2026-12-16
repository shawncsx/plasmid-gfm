#!/bin/bash
for q in GENERanno evo2 NTv3; do
  echo "=== $q"
  curl -sL --max-time 30 "https://hf-mirror.com/api/models?search=${q}&limit=15" | python3 -c "import sys,json; d=json.load(sys.stdin); print('\n'.join(x['id'] for x in d))" 2>&1 | head -n 20
done
echo "=== specific"
for m in InstaDeepAI/NTv3_650M_post InstaDeepAI/NTv3_pretrained arcinstitute/savanna_evo2_7b_base; do
  echo "-- $m"
  curl -sL --max-time 30 "https://hf-mirror.com/api/models/${m}" | python3 -c "import sys,json; d=json.load(sys.stdin); print(d.get('id'), d.get('gated'), d.get('tags',[])[:8], d.get('safetensors',{}).get('total'))" 2>&1 | head -n 3
done
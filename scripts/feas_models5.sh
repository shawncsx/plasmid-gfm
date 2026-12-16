#!/bin/bash
for m in GenerTeam/GENERanno-prokaryote-0.5b-base InstaDeepAI/NTv3_650M_pre InstaDeepAI/NTv3_650M_post arcinstitute/savanna_evo2_7b_base; do
  echo "=== $m"
  curl -sL --max-time 30 "https://hf-mirror.com/api/models/${m}" | python3 -c "
import sys,json
d=json.load(sys.stdin)
print('id',d.get('id'),'gated',d.get('gated'),'total',d.get('safetensors',{}).get('total'))
print('files',[s['rfilename'] for s in d.get('siblings',[])][:20])
"
done
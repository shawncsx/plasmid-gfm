#!/bin/bash
echo "=== GENERanno"
curl -sL --max-time 30 "https://huggingface.co/api/models?search=GENERanno&limit=20" | python3 -c "import sys,json; d=json.load(sys.stdin); print('\n'.join(x['id'] for x in d[:20]))"
echo "=== evo2"
curl -sL --max-time 30 "https://huggingface.co/api/models?search=evo2&limit=30" | python3 -c "import sys,json; d=json.load(sys.stdin); print('\n'.join(x['id'] for x in d[:30]))"
echo "=== NTv3"
curl -sL --max-time 30 "https://huggingface.co/api/models?search=NTv3&limit=30" | python3 -c "import sys,json; d=json.load(sys.stdin); print('\n'.join(x['id'] for x in d[:30]))"
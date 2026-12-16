#!/bin/bash
for q in dnabert nucleotide-transformer; do
  echo "=== $q ==="
  timeout 25 curl -s -X POST "https://www.modelscope.cn/api/v1/dolphin/models" \
    -H "Content-Type: application/json" \
    -d "{\"PageSize\":10,\"PageNumber\":1,\"Query\":\"$q\",\"SortBy\":\"Default\"}" | python -c "
import json,sys
d=json.load(sys.stdin)
for m in d.get('Data',{}).get('Model',{}).get('Models',[]) or []:
    print(m.get('Path'),'/',m.get('Name'),'|',m.get('Downloads'))
" 2>/dev/null || echo parse-fail
done
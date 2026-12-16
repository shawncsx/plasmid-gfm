#!/bin/bash
for m in "AI-ModelScope/DNABERT-2-117M" "AI-ModelScope/nucleotide-transformer-v2-500m-multi-species"; do
  echo "=== $m ==="
  timeout 25 curl -s "https://www.modelscope.cn/api/v1/models/$m/repo/files?Revision=master&Recursive=true" | head -c 1200
  echo ""
done
#!/bin/bash
check() {
  code=$(timeout 25 curl -sL -o /dev/null -w "%{http_code}" "$1")
  echo "$code  $1"
}
check https://hf-mirror.com/zhihan1996/DNABERT-2-117M/resolve/main/config.json
check https://hf-mirror.com/InstaDeepAI/nucleotide-transformer-v2-500m-multi-species/resolve/main/config.json
check https://hf-mirror.com/facebook/esm2_t12_35M_UR50D/resolve/main/config.json
echo "=== modelscope ==="
check https://www.modelscope.cn/api/v1/models/AI-ModelScope/DNABERT-2-117M
check https://www.modelscope.cn/api/v1/models/AI-ModelScope/nucleotide-transformer-v2-500m-multi-species
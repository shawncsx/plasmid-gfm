#!/bin/bash
P="zhihan1996/DNABERT-2-117M/resolve/main/pytorch_model.bin"
for base in https://hf-mirror.com https://huggingface.moeyy.xyz https://hf-api.com https://hf.space; do
  s=$(timeout 18 curl -sL -o /dev/null -w "%{size_download}" "$base/$P" 2>/dev/null)
  echo "$base -> ${s:-0} bytes in 18s"
done
echo "=== modelscope model pages ==="
for u in \
 "https://www.modelscope.cn/models/AI-ModelScope/DNABERT-2-117M" \
 "https://www.modelscope.cn/models/DNABERT/DNABERT-2-117M" \
 "https://www.modelscope.cn/models/AI-ModelScope/nucleotide-transformer-v2-500m-multi-species" \
 "https://www.modelscope.cn/models/InstaDeepAI/nucleotide-transformer-v2-500m-multi-species" ; do
  echo "$(timeout 15 curl -s -o /dev/null -w '%{http_code}' -L "$u")  $u"
done
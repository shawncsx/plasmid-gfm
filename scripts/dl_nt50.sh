#!/bin/bash
# 下载 NT-v2 50M（hf-mirror，断点续传重试）
D=/Date/user/models/nt50
mkdir -p $D
U=https://hf-mirror.com/InstaDeepAI/nucleotide-transformer-v2-50m-multi-species/resolve/main
for f in config.json esm_config.py modeling_esm.py pytorch_model.bin tokenizer_config.json special_tokens_map.json vocab.txt; do
  for i in $(seq 1 40); do
    wget -q -c --timeout=30 --tries=3 -O "$D/$f" "$U/$f" && break
    echo "retry $f $i $(date +%T)"
    sleep 5
  done
  echo "done $f $(stat -c %s $D/$f 2>/dev/null) $(date +%T)"
done
echo NT50DLDONE
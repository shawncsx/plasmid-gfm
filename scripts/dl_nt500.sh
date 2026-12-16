#!/bin/bash
# Download NT-v2 500M weights (pytorch_model.bin ~2GB) from hf-mirror with resume.
D=/Date/user/models/nt500
mkdir -p $D
U=https://hf-mirror.com/InstaDeepAI/nucleotide-transformer-v2-500m-multi-species/resolve/main
for f in config.json esm_config.py modeling_esm.py pytorch_model.bin tokenizer_config.json special_tokens_map.json vocab.txt; do
  if [ -s "$D/$f" ]; then echo "skip existing $f $(stat -c %s $D/$f)"; continue; fi
  for i in $(seq 1 60); do
    wget -q -c --timeout=30 --tries=3 --show-progress -O "$D/$f" "$U/$f" && break
    echo "retry $f $i $(date +%T)"
    sleep 5
  done
  echo "done $f $(stat -c %s $D/$f 2>/dev/null) $(date +%T)"
done
echo NT500DLDONE
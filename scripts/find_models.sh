#!/bin/bash
echo "=== /Date top ==="
ls /Date 2>/dev/null | head -20
echo "=== 他人 HF 缓存 ==="
for d in /home/*/.cache/huggingface/hub; do
  ls -d "$d"/*dnabert* "$d"/*nucleotide* "$d"/*DNABERT* 2>/dev/null
done
echo "=== /Date 下的模型目录 ==="
ls -d /Date/*/*/models 2>/dev/null | head -20
echo "=== 模糊查找 ==="
find /Date -maxdepth 4 -iname '*dnabert*' -o -maxdepth 4 -iname '*nucleotide*transformer*' 2>/dev/null | head -20
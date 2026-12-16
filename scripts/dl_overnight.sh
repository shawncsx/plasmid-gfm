#!/bin/bash
# 夜间下载：wget 断点续传循环，完成后自动跑对照评测
cd /path/to/plasmid_gfm_pilot
DEST=/Date/user/models/dnabert2
mkdir -p "$DEST"
BASE="https://hf-mirror.com/zhihan1996/DNABERT-2-117M/resolve/main"
for f in tokenizer.json tokenizer_config.json config.json bert_layers.py bert_padding.py configuration_bert.py flash_attn_attn.py generation_config.json; do
  [ "$f" = "flash_attn_attn.py" ] && continue
  [ -s "$DEST/$f" ] && continue
  wget -q -c -T 30 -t 5 -O "$DEST/$f" "$BASE/$f" || true
done
[ -s "$DEST/flash_attn_triton.py" ] || wget -q -c -T 30 -t 5 -O "$DEST/flash_attn_triton.py" "$BASE/flash_attn_triton.py" || true

TOTAL=468354983
for i in $(seq 1 400); do
  have=$(stat -c %s "$DEST/pytorch_model.bin" 2>/dev/null || echo 0)
  if [ "$have" -ge "$TOTAL" ]; then break; fi
  echo "attempt $i size=$have"
  wget -c -T 30 -t 3 -O "$DEST/pytorch_model.bin" "$BASE/pytorch_model.bin" 2>&1 | tail -1
  sleep 5
done
have=$(stat -c %s "$DEST/pytorch_model.bin" 2>/dev/null || echo 0)
echo "final size=$have / $TOTAL"
if [ "$have" -ge "$TOTAL" ]; then
  echo DOWNLOAD_OK
  bash run_bench.sh
else
  echo DOWNLOAD_INCOMPLETE
fi
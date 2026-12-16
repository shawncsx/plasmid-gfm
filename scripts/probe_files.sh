#!/bin/bash
echo "=== API ==="
timeout 25 curl -sL "https://hf-mirror.com/api/models/zhihan1996/DNABERT-2-117M" -o /tmp/api1.json -w "%{http_code}\n"
head -c 300 /tmp/api1.json; echo ""
python - <<'EOF' 2>/dev/null
import json
try:
    d=json.load(open('/tmp/api1.json'))
    print([f['rfilename'] for f in d.get('siblings',[])])
except Exception as e:
    print('err',e)
EOF
echo "=== file probe ==="
for f in config.json pytorch_model.bin tokenizer_config.json tokenizer.json vocab.txt special_tokens_map.json bert_layers.py bert_config.json; do
  c=$(timeout 12 curl -sL -o /dev/null -w "%{http_code}" "https://hf-mirror.com/zhihan1996/DNABERT-2-117M/resolve/main/$f")
  echo "$c $f"
done
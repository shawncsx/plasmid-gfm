#!/bin/bash
for u in "https://huggingface.co/api/models/InstaDeepAI/NTv3_650M_post" "https://huggingface.co/api/models/InstaDeepAI/NTv3_pretrained" "https://huggingface.co/api/models/arcinstitute/savanna_evo2_7b_base" "https://huggingface.co/api/models?search=GENERanno&limit=10"; do
  echo "=== $u"
  curl -sL --max-time 30 -w "\nHTTP %{http_code} size %{size_download}\n" "$u" | head -c 500
  echo
done
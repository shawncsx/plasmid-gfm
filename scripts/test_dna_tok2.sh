#!/bin/bash
cd /Date/user/models/dnabert2 && ls -l
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
$PY - <<'EOF'
import traceback
from transformers import AutoTokenizer
for fast in (True,):
    try:
        t = AutoTokenizer.from_pretrained("/Date/user/models/dnabert2", trust_remote_code=True, use_fast=fast)
        enc = t("ACGT" * 125, return_tensors="pt")
        print("fast=", fast, type(t).__name__, "vocab", t.vocab_size, "tokens", enc["input_ids"].shape)
    except Exception:
        traceback.print_exc()
EOF
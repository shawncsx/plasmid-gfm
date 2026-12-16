#!/bin/bash
cd /path/to/plasmid_gfm_pilot
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
$PY - <<'EOF'
import traceback
try:
    import triton
    print("triton", triton.__version__)
except Exception as e:
    print("no triton:", e)
try:
    from transformers import AutoTokenizer
    t = AutoTokenizer.from_pretrained("/Date/user/models/dnabert2", trust_remote_code=True)
    print("tokenizer ok", type(t).__name__, "vocab", t.vocab_size, "maxlen", t.model_max_length)
    enc = t("ACGT" * 125, return_tensors="pt")
    print("tokens for 500bp:", enc["input_ids"].shape)
except Exception:
    traceback.print_exc()
EOF
ls /Date/user/models/dnabert2
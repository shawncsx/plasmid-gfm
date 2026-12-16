#!/bin/bash
cd /path/to/plasmid_gfm_pilot
export CUDA_VISIBLE_DEVICES=1
PY=/Date/user/venv_tf4/bin/python
$PY - <<'EOF'
import torch, traceback
from transformers import AutoTokenizer, AutoModel
p = "/Date/user/models/dnabert2"
try:
    tok = AutoTokenizer.from_pretrained(p, trust_remote_code=True)
    e = tok("ACGT" * 125, return_tensors="pt")
    print("tok", type(tok).__name__, tok.vocab_size, e["input_ids"].shape)
    m = AutoModel.from_pretrained(p, trust_remote_code=True, torch_dtype=torch.float32, device_map={"": "cuda:0"}).eval()
    with torch.no_grad():
        o = m(**e, output_hidden_states=True)
    print("OK layers", len(o.hidden_states), o.hidden_states[-1].shape)
except Exception:
    traceback.print_exc()
EOF
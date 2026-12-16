#!/bin/bash
cd /path/to/plasmid_gfm_pilot
export CUDA_VISIBLE_DEVICES=1
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
$PY - <<'EOF'
import torch, traceback
from transformers import AutoTokenizer, AutoModel, AutoConfig
p = "/Date/user/models/dnabert2"
try:
    tok = AutoTokenizer.from_pretrained(p, trust_remote_code=True, use_fast=True)
    print("tok", type(tok).__name__, tok.vocab_size)
    e = tok("ACGT" * 125, return_tensors="pt")
    print("tokens", e["input_ids"].shape)
    cfg = AutoConfig.from_pretrained(p, trust_remote_code=True)
    for a, v in (("pad_token_id", 0), ("sep_token_id", 1)):
        if getattr(cfg, a, None) is None:
            setattr(cfg, a, v)
    m = AutoModel.from_pretrained(p, config=cfg, trust_remote_code=True, dtype=torch.float32,
                                  device_map={"": "cuda:0"}).eval()
    with torch.no_grad():
        o = m(**e, output_hidden_states=True)
    print("layers", len(o.hidden_states), "dim", o.hidden_states[-1].shape)
except Exception:
    traceback.print_exc()
EOF
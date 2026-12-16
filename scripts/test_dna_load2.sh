#!/bin/bash
cd /path/to/plasmid_gfm_pilot
export CUDA_VISIBLE_DEVICES=1
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
$PY - <<'EOF'
import torch, traceback
from transformers import AutoTokenizer, AutoModel, AutoConfig
p = "/Date/user/models/dnabert2"
tok = AutoTokenizer.from_pretrained(p, trust_remote_code=True, use_fast=True)
cfg = AutoConfig.from_pretrained(p, trust_remote_code=True)
for a, v in (("pad_token_id", 0), ("sep_token_id", 1)):
    if getattr(cfg, a, None) is None:
        setattr(cfg, a, v)
e = tok("ACGT" * 125, return_tensors="pt")
for kwargs in (dict(), dict(low_cpu_mem_usage=False)):
    try:
        m = AutoModel.from_pretrained(p, config=cfg, trust_remote_code=True, **kwargs).eval()
        m = m.to("cuda:0")
        with torch.no_grad():
            o = m(**{k: v.to("cuda:0") for k, v in e.items()}, output_hidden_states=True)
        print("OK", kwargs, "layers", len(o.hidden_states), o.hidden_states[-1].shape)
        break
    except Exception as ex:
        print("FAIL", kwargs, type(ex).__name__, str(ex)[:200])
EOF
#!/bin/bash
cd /path/to/plasmid_gfm_pilot
export CUDA_VISIBLE_DEVICES=1
PY=/Date/user/venv_tf4/bin/python
$PY - <<'EOF'
import sys, torch, traceback
from transformers import AutoTokenizer
from transformers.dynamic_module_utils import get_class_from_dynamic_module
p = "/Date/user/models/dnabert2"
tok = AutoTokenizer.from_pretrained(p, trust_remote_code=True)
Cls = get_class_from_dynamic_module("bert_layers.BertModel", p)
mod = sys.modules["transformers_modules.dnabert2.bert_layers"]
mod.flash_attn_qkvpacked_func = None   # triton 3.6 与旧 kernel 不兼容，走 PyTorch 路径
try:
    m = Cls.from_pretrained(p).eval().to("cuda:0")
    e = tok("ACGT" * 125, return_tensors="pt")
    with torch.no_grad():
        o = m(**{k: v.to("cuda:0") for k, v in e.items()}, output_hidden_states=True)
    print("OK layers", len(o.hidden_states), tuple(o.hidden_states[-1].shape))
except Exception:
    traceback.print_exc()
EOF
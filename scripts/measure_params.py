#!/usr/bin/env python
"""Read Genos-m safetensors headers (no weight loading) and report exact parameter counts."""
import json, glob, os
from safetensors import safe_open

MODEL = "/path/to/models/models/Genos-m"
idx = json.load(open(os.path.join(MODEL, "model.safetensors.index.json")))
total = 0
by_kind = {"embed": 0, "attn": 0, "moe": 0, "router": 0, "norm": 0, "lm_head": 0, "other": 0}
shards = sorted(glob.glob(os.path.join(MODEL, "model-*.safetensors")))
seen = set()
for sh in shards:
    with safe_open(sh, framework="pt") as f:
        for k in f.keys():
            if k in seen:
                continue
            seen.add(k)
            sl = f.get_slice(k)
            shape = sl.get_shape()
            if k in ("model.embed_tokens.weight",):
                n = 1
                for d in shape: n *= d
                by_kind["embed"] += n
            elif "lm_head" in k:
                n = 1
                for d in shape: n *= d
                by_kind["lm_head"] += n
            elif "experts" in k or "gate_proj" in k or "up_proj" in k or "down_proj" in k:
                n = 1
                for d in shape: n *= d
                by_kind["moe"] += n
            elif "gate.weight" in k:
                n = 1
                for d in shape: n *= d
                by_kind["router"] += n
            elif "self_attn" in k:
                n = 1
                for d in shape: n *= d
                by_kind["attn"] += n
            elif "norm" in k:
                n = 1
                for d in shape: n *= d
                by_kind["norm"] += n
            else:
                n = 1
                for d in shape: n *= d
                by_kind["other"] += n
            total += n
cfg = json.load(open(os.path.join(MODEL, "config.json")))
print("n_tensors", len(seen))
print("total", total, f"{total/1e9:.4f}B")
print(json.dumps(by_kind, indent=1))
print("config_hidden", cfg.get("hidden_size"), "layers", cfg.get("num_hidden_layers"),
      "experts", cfg.get("num_local_experts"), "topk", cfg.get("num_experts_per_tok"),
      "inter", cfg.get("intermediate_size"), "vocab", cfg.get("vocab_size"),
      "max_pos", cfg.get("max_position_embeddings"), "rope", cfg.get("rope_theta"))
print("index_total_size", idx.get("metadata", {}).get("total_size"))
# active params estimate for MoE: attention/norm/embed are active per token; 2 of 32 experts active
cfg_active = by_kind["embed"] + by_kind["attn"] + by_kind["norm"] + by_kind["router"] + by_kind["lm_head"] + by_kind["other"] + by_kind["moe"] * cfg["num_experts_per_tok"] / cfg["num_local_experts"]
print("active_est_no_embed_or_head", f"{(by_kind['attn']+by_kind['norm']+by_kind['router']+by_kind['moe']*cfg['num_experts_per_tok']/cfg['num_local_experts'])/1e9:.4f}B")
print("active_est_with_embed_head", f"{cfg_active/1e9:.4f}B")
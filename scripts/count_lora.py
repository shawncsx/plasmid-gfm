#!/usr/bin/env python
import json, sys, os
from safetensors import safe_open
for d in sys.argv[1:]:
    cfg = json.load(open(os.path.join(d, "adapter_config.json")))
    p = os.path.join(d, "adapter_model.safetensors")
    tot = 0; by = {}
    with safe_open(p, framework="pt") as f:
        for k in f.keys():
            n = 1
            for x in f.get_slice(k).get_shape(): n *= x
            tot += n
            mod = ".".join(k.split(".")[-2:])
            by[mod] = by.get(mod, 0) + n
    print(os.path.basename(d.rstrip("/")), "r", cfg.get("r"), "alpha", cfg.get("lora_alpha"), "targets", cfg.get("target_modules"), "total", tot, f"{tot/1e6:.3f}M", f"{100*tot/4870530048:.4f}%")
    print("  ", by)
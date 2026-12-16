#!/usr/bin/env python
"""基座 vs LoRA 对照图：leave-genus-out 均值/最差 + 宿主可解码性。"""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = "/path/to/plasmid_gfm_pilot"
TASKS = ["T1", "T2", "T3"]
NAMES = {"T1": "T1 IS boundary", "T2": "T2 ARG CDS", "T3": "T3 ARG boundary"}


def load(p):
    return json.load(open(p)) if os.path.exists(p) else None


base = load(f"{ROOT}/results/lgout.json")
lora = load(f"{ROOT}/results/lgout_lora.json")
hb = load(f"{ROOT}/results/host_decod_base.json")
hl = load(f"{ROOT}/results/host_decod_lora.json")

fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
a = ax[0]
w = 0.35
for i, t in enumerate(TASKS):
    s = base[t]["summary"]["L12"]
    a.bar(i - w / 2, s[0], w, color="#2b6cb0", label="base Genos-m" if i == 0 else None)
    a.plot(i - w / 2, s[2], marker="v", color="#1a365d", ms=6)
    if lora:
        s2 = lora[t]["summary"]["L12"]
        a.bar(i + w / 2, s2[0], w, color="#c05621", label="+ LoRA (ours)" if i == 0 else None)
        a.plot(i + w / 2, s2[2], marker="v", color="#7b341e", ms=6)
        a.text(i, max(s[0], s2[0]) + 0.02, f"{s2[0]-s[0]:+.3f}", ha="center", fontsize=8)
a.axhline(0.5, ls="--", c="grey", lw=1)
a.set_xticks(range(3)); a.set_xticklabels([NAMES[t] for t in TASKS], fontsize=9)
a.set_ylim(0.4, 1.0); a.set_ylabel("AUROC (leave-genus-out, L12)")
a.set_title("A  Cross-lineage transfer (bar = mean, triangle = worst genus)", fontsize=10)
a.legend(fontsize=8, loc="lower right")

b = ax[1]
if hb:
    ks = ["L6", "L12"] if ("L6" in hb and "L6" in (hl or {})) else ["L12"]
    x = np.arange(len(ks))
    b.bar(x - w / 2, [hb[k][0] for k in ks], w, yerr=[hb[k][1] for k in ks], capsize=3,
          color="#2b6cb0", label="base Genos-m")
    if hl:
        b.bar(x + w / 2, [hl[k][0] for k in ks], w, yerr=[hl[k][1] for k in ks], capsize=3,
              color="#c05621", label="+ LoRA (ours)")
    b.axhline(1 / 7, ls="--", c="grey", lw=1)
    b.set_xticks(x); b.set_xticklabels(ks); b.set_ylim(0, 1)
    b.set_ylabel("balanced accuracy (7 genera)")
    b.set_title("B  Host genus decodability (lower = less entangled)", fontsize=10)
    b.legend(fontsize=8)

plt.tight_layout()
out = f"{ROOT}/results/compare_figure.png"
plt.savefig(out, dpi=200)
print("saved", out)
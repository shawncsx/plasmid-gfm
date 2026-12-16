#!/usr/bin/env python
"""同协议（27 训练属 / 7 留出属）下，基座 vs 边界感知继续预训练。"""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = "/path/to/plasmid_gfm_pilot"
TASKS = ["T1", "T2", "T3"]
NAMES = {"T1": "T1 IS boundary", "T2": "T2 ARG CDS", "T3": "T3 ARG boundary"}
base = json.load(open(f"{ROOT}/results/frozen_hold7.json"))
lora = json.load(open(f"{ROOT}/results/lora2_hold7.json"))

fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2))
for ax, key, title in ((axes[0], "_mean", "Mean AUROC over 7 held-out genera"),
                       (axes[1], "_min", "Worst held-out genus")):
    x = np.arange(len(TASKS)); w = 0.34
    b = [base[t][key] for t in TASKS]
    l = [lora[t][key] for t in TASKS]
    ax.bar(x - w / 2, b, w, color="#2b6cb0", label="base Genos-m")
    ax.bar(x + w / 2, l, w, color="#c05621", label="+ boundary-aware LoRA")
    for i, (bb, ll) in enumerate(zip(b, l)):
        ax.text(i, max(bb, ll) + 0.015, f"{ll-bb:+.3f}", ha="center", fontsize=8)
    ax.set_xticks(x); ax.set_xticklabels([NAMES[t] for t in TASKS], fontsize=9)
    ax.set_ylim(0.4, 1.0); ax.axhline(0.5, ls="--", c="grey", lw=1)
    ax.set_title(title, fontsize=10)
    ax.legend(fontsize=8, loc="lower right")
axes[0].set_ylabel("AUROC")
plt.tight_layout()
plt.savefig(f"{ROOT}/results/final_figure.png", dpi=200)
print("saved")
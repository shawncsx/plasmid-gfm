#!/usr/bin/env python
"""leave-genus-out 基线图：每个任务一张分面，横轴为留出属，L12 vs 4-mer 的 AUROC。"""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = "/path/to/plasmid_gfm_pilot"
TASKS = ["T1", "T2", "T3"]
NAMES = {"T1": "T1 IS boundary", "T2": "T2 ARG CDS", "T3": "T3 ARG boundary"}

d = json.load(open(f"{ROOT}/results/lgout.json"))

fig, axes = plt.subplots(1, 3, figsize=(17, 5.6), sharey=True)
for ax, t in zip(axes, TASKS):
    per = d[t]["per_genus"]
    keys = [g for g in per if g != "n_test"]
    keys.sort(key=lambda g: per[g]["L12"][0])
    x = np.arange(len(keys))
    for name, color in (("L12", "#2b6cb0"), ("4mer", "#c05621")):
        ys = [per[g][name][0] for g in keys]
        ax.plot(x, ys, "o-", color=color, label=name, ms=5)
    ax.axhline(0.5, ls="--", c="grey", lw=1)
    s = d[t]["summary"]["L12"]
    ax.axhline(s[0], ls=":", c="#2b6cb0", lw=1)
    ax.set_title(f"{NAMES[t]}   (L12 mean {s[0]:.2f}, min {s[2]:.2f})", fontsize=10)
    ax.set_xticks(x)
    ax.set_xticklabels(keys, rotation=62, ha="right", fontsize=6.2)
    ax.grid(alpha=0.25)
axes[0].set_ylabel("AUROC on held-out genus")
axes[0].legend(fontsize=8)
plt.suptitle("Leave-genus-out baseline (train on all other genera)", fontsize=12)
plt.tight_layout()
plt.savefig(f"{ROOT}/results/lgout_figure.png", dpi=200)
print("saved lgout_figure.png")
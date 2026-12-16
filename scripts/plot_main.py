#!/usr/bin/env python
"""主图：500bp vs 2kb，冻结 vs v3，三个任务。"""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = "/path/to/plasmid_gfm_pilot"
R = f"{ROOT}/results"


def load(p):
    return json.load(open(f"{R}/{p}"))


b5 = load("frozen_hold7.json")
v5 = load("lora3_hold7.json")
b2 = {"T1": load("t1w_base_L12.json"), "T2": load("t2w_base_L12.json"), "T3": load("t3w_L12.json")}
v2k = {"T1": load("t1w_v3_L12.json"), "T2": load("t2w_v3_L12.json"), "T3": load("t3w_L12_v3.json")}

tasks = ["T1", "T2", "T3"]
labels = ["T1  IS boundary", "T2  ARG CDS", "T3  ARG boundary"]
series = [("frozen, 500 bp", "#2b6cb0", lambda t: (b5[t]["_mean"], b5[t]["_min"])),
          ("frozen, 2 kb", "#7fb3d5", lambda t: (b2[t]["mean"], b2[t]["min"])),
          ("+LoRA v3, 500 bp", "#c05621", lambda t: (v5[t]["_mean"], v5[t]["_min"])),
          ("+LoRA v3, 2 kb", "#f0a07a", lambda t: (v2k[t]["mean"], v2k[t]["min"]))]

fig, ax = plt.subplots(figsize=(9.2, 4.4))
w = 0.2
for j, (name, c, f) in enumerate(series):
    for i, t in enumerate(tasks):
        m, mn = f(t)
        ax.bar(i + (j - 1.5) * w, m, w, color=c, label=name if i == 0 else None)
        ax.plot(i + (j - 1.5) * w, mn, marker="_", color="k", ms=10, mew=2)
ax.set_xticks(range(3)); ax.set_xticklabels(labels, fontsize=10)
ax.set_ylim(0.50, 0.95)
ax.set_ylabel("AUROC (27 train genera / 7 held-out genera)", fontsize=9)
ax.set_title("Mean (bars) and worst held-out genus (ticks): context length dominates for boundary tasks",
             fontsize=9.5)
ax.legend(fontsize=8, ncol=2, loc="upper left")
ax.axhline(0.5, color="grey", lw=0.6, ls=":")
plt.tight_layout()
plt.savefig(f"{R}/main_figure.png", dpi=220)
print("saved main_figure.png")
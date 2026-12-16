#!/usr/bin/env python
"""v3 汇总图：分任务增益 + T3 的窗口尺度消融。"""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = "/path/to/plasmid_gfm_pilot"
base = json.load(open(f"{ROOT}/results/frozen_hold7.json"))
v2 = json.load(open(f"{ROOT}/results/lora2_hold7.json"))
v3 = json.load(open(f"{ROOT}/results/lora3_hold7.json"))
t3w_b = json.load(open(f"{ROOT}/results/t3w_L12.json"))
t3w_v = json.load(open(f"{ROOT}/results/t3w_L12_v3.json"))

fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.3))

# A: 500bp 三任务，base / v2 / v3
a = ax[0]
tasks = ["T1", "T2", "T3"]
w = 0.26
for j, (name, d, c) in enumerate((("base", base, "#2b6cb0"), ("v2 boundary", v2, "#a0aec0"),
                                  ("v3 ARG-family", v3, "#c05621"))):
    for i, t in enumerate(tasks):
        a.bar(i + (j - 1) * w, d[t]["_mean"], w, color=c, label=name if i == 0 else None)
        a.plot(i + (j - 1) * w, d[t]["_min"], marker="_", color="k", ms=9)
a.set_xticks(range(3)); a.set_xticklabels(["T1 IS boundary", "T2 ARG CDS", "T3 ARG boundary"], fontsize=9)
a.set_ylim(0.5, 0.95); a.set_ylabel("AUROC (27 train / 7 held-out genera)")
a.set_title("A  500 bp windows: mean (bars) and worst genus (ticks)", fontsize=10)
a.legend(fontsize=8, loc="lower right")

# B: T3 窗口尺度
b = ax[1]
x = np.arange(2); w = 0.32
b.bar(x - w / 2, [base["T3"]["_mean"], t3w_b["mean"]], w, color="#2b6cb0", label="base")
b.bar(x + w / 2, [v3["T3"]["_mean"], t3w_v["mean"]], w, color="#c05621", label="v3 ARG-family")
for i, (lo, hi) in enumerate([(base["T3"]["_min"], t3w_b["min"]), (v3["T3"]["_min"], t3w_v["min"])]):
    b.plot([i - w / 2, i + w / 2], [lo, hi], "k_", ms=12)
for i, (m0, m1) in enumerate([(base["T3"]["_mean"], t3w_b["mean"]), (v3["T3"]["_mean"], t3w_v["mean"])]):
    b.text(i, max(m0, m1) + 0.02, f"{m1-m0:+.3f}", ha="center", fontsize=8)
b.set_xticks(x); b.set_xticklabels(["500 bp window", "2 kb window"], fontsize=9)
b.set_ylim(0.5, 0.95); b.set_ylabel("AUROC (T3)")
b.set_title("B  T3: context length is the biggest lever", fontsize=10)
b.legend(fontsize=8, loc="lower right")

plt.tight_layout()
plt.savefig(f"{ROOT}/results/v3_figure.png", dpi=200)
print("saved")
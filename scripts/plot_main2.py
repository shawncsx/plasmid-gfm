#!/usr/bin/env python
"""论文主图（v2）：2kb 尺度下 冻结 / v3(512) / v4(2k)，以及 500bp 对照与 DNABERT-2。"""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R = "/path/to/plasmid_gfm_pilot/results"


def L(p):
    return json.load(open(f"{R}/{p}"))


b5 = L("frozen_hold7.json")
v5 = L("lora3_hold7.json")
v5b = L("lora3s1_hold7.json")
b2 = {"T1": L("t1w_base_L12.json"), "T2": L("t2w_base_L12.json"), "T3": L("t3w_L12.json")}
v3_2k = {"T1": L("t1w_v3_L12.json"), "T2": L("t2w_v3_L12.json"), "T3": L("t3w_L12_v3.json")}
v4a = {"T1": L("t1w_v4_L12.json"), "T2": L("t2w_v4_L12.json"), "T3": L("t3w_v4_L12.json")}
v4b = {"T1": L("t1w_v4s1_L12.json"), "T2": L("t2w_v4s1_L12.json"), "T3": L("t3w_v4s1_L12.json")}
v4 = {t: {"mean": (v4a[t]["mean"] + v4b[t]["mean"]) / 2,
          "min": (v4a[t]["min"] + v4b[t]["min"]) / 2} for t in ("T1", "T2", "T3")}
dna = {"T1": L("dna_t1w_L12.json"), "T2": L("dna_t2w_L12.json"), "T3": L("dna_t3w_L12.json")}

tasks = ["T1", "T2", "T3"]
labels = ["T1  IS boundary", "T2  ARG CDS", "T3  ARG boundary"]

fig, ax = plt.subplots(1, 2, figsize=(12.4, 4.5), gridspec_kw={"width_ratios": [1.35, 1]})

# A: 2kb 三个模型 + 500bp 参考
a = ax[0]
w = 0.2
rows = [("500 bp, frozen", "#9ecae1", lambda t: (b5[t]["_mean"], b5[t]["_min"])),
        ("2 kb, frozen", "#2b6cb0", lambda t: (b2[t]["mean"], b2[t]["min"])),
        ("2 kb, adapter@512 (v3)", "#e8a87c", lambda t: (v3_2k[t]["mean"], v3_2k[t]["min"])),
        ("2 kb, adapter@2k (v4)", "#c05621", lambda t: (v4[t]["mean"], v4[t]["min"]))]
for j, (name, c, f) in enumerate(rows):
    for i, t in enumerate(tasks):
        m, mn = f(t)
        a.bar(i + (j - 1.5) * w, m, w, color=c, label=name if i == 0 else None)
        a.plot(i + (j - 1.5) * w, mn, marker="_", color="k", ms=10, mew=2)
a.set_xticks(range(3)); a.set_xticklabels(labels, fontsize=9.5)
a.set_ylim(0.5, 1.0); a.set_ylabel("AUROC (27 train / 7 held-out genera)", fontsize=9)
a.set_title("A  Matching the adaptation scale to the evaluation scale", fontsize=10)
a.legend(fontsize=7.6, ncol=2, loc="upper left")
a.axhline(0.5, color="grey", lw=0.6, ls=":")

# B: 基座对照（500bp）
b = ax[1]
w = 0.26
rows = [("4-mer", "#c7c7c7", lambda t: (0.617, 0.585, 0.588)[tasks.index(t)]),
        ("DNABERT-2", "#8c96c6", lambda t: (0.661 if t == "T1" else 0.619 if t == "T2" else 0.596)),
        ("Genos-m", "#2b6cb0", lambda t: b5[t]["_mean"])]
for j, (name, c, f) in enumerate(rows):
    for i, t in enumerate(tasks):
        b.bar(i + (j - 1) * w, f(t), w, color=c, label=name if i == 0 else None)
b.set_xticks(range(3)); b.set_xticklabels(["T1", "T2", "T3"], fontsize=9.5)
b.set_ylim(0.5, 0.95); b.set_ylabel("AUROC, 500 bp, frozen", fontsize=9)
b.set_title("B  Baselines: a 117M GFM sits at composition level", fontsize=10)
b.legend(fontsize=8, loc="upper right")

plt.tight_layout()
plt.savefig(f"{R}/main_figure2.png", dpi=220)
print("saved")
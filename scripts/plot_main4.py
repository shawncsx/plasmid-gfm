"""论文主图 v4：A 面板 2kb 27/7 四柱（冻结 / v4 未过滤 / v4 随机701 / v4 属过滤，均值+最差属）；
B 面板 500bp 基线阶梯（含 NT-v2 500M 最优层）。"""
import json
import os
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(os.environ.get("PLASMID_GFM_ROOT", Path(__file__).resolve().parents[1]))
R = ROOT / "results"
OUT = ROOT / "figures" / "main_figure4.png"


def J(n):
    return json.load(open(R / n, encoding="utf-8"))


def seedavg(ds):
    return (float(np.mean([d["mean"] for d in ds])),
            float(np.mean([d["min"] for d in ds])),
            float(min(d["min"] for d in ds)))


frozen = J("frozen_hold7.json")
base = {}
for t in ("T1", "T2", "T3"):
    d = frozen[t]
    base[t] = (d["_mean"], d["_min"])

tasks = ["t1w", "t2w", "t3w"]
tkeys = ["T1", "T2", "T3"]
rows = {}
for t, k in zip(tasks, tkeys):
    unf = seedavg([J(f"{t}_v4_L12.json"), J(f"{t}_v4s1_L12.json")])
    ctrl = seedavg([J(f"{t}_v4ctrl_L12.json"), J(f"{t}_v4ctrl_s1_L12.json")])
    filt = seedavg([J(f"{t}_v4filt_L12.json"), J(f"{t}_v4filt_s1_L12.json")])
    rows[t] = {"frozen": base[k], "unf": (unf[0], min(unf[2], unf[1])),
               "ctrl": (ctrl[0], ctrl[2]), "filt": (filt[0], filt[2])}

fig, ax = plt.subplots(1, 2, figsize=(13.4, 4.7), gridspec_kw={"width_ratios": [1.5, 1.15]})

a = ax[0]
w = 0.2
order = [("frozen", "frozen", "#8c8c8c"),
         ("unf", "v4 unfiltered (1,414 plasmids)", "#e69138"),
         ("ctrl", "v4 random 701 (2 seeds)", "#4c78a8"),
         ("filt", "v4 genus-filtered 701 (2 seeds)", "#3d8f6b")]
labels = ["T1  IS boundary", "T2  ARG CDS", "T3  ARG boundary"]
for j, (k, name, c) in enumerate(order):
    for i, t in enumerate(tasks):
        m, mn = rows[t][k]
        a.bar(i + (j - 1.5) * w, m, w, color=c, label=name if i == 0 else None)
        a.plot(i + (j - 1.5) * w, mn, marker="_", color="k", ms=9, mew=2)
        a.text(i + (j - 1.5) * w, m + 0.008, f"{m:.3f}", ha="center", fontsize=6.2)
a.set_xticks(range(3)); a.set_xticklabels(labels, fontsize=9.5)
a.set_ylim(0.55, 1.02)
a.set_ylabel("AUROC (2 kb, 27 train / 7 held-out genera)", fontsize=8.8)
a.set_title("A  Size-matched random-701 control isolates lineage memory", fontsize=10)
a.legend(fontsize=7.2, ncol=2, loc="upper left", framealpha=0.95)
a.grid(axis="y", alpha=0.25)

b = ax[1]
w = 0.14
nt = {}
for k in ("T1", "T2", "T3"):
    tab = J("bench_nt500.json")["hold7"][k]
    nt[k] = max(v["mean"] for v in tab.values())
fast = {"T1": 0.617, "T2": 0.585, "T3": 0.588}
cnn = {"T1": 0.712, "T2": 0.666, "T3": 0.636}
dna = {"T1": 0.661, "T2": 0.619, "T3": 0.596}
nt50 = {"T1": 0.664, "T2": 0.634, "T3": 0.607}
brows = [("4-mer", "#c7c7c7", fast),
         ("from-scratch CNN", "#d9c6a5", cnn),
         ("DNABERT-2 (117M)", "#8c96c6", dna),
         ("NT-v2 50M", "#756bb1", nt50),
         ("NT-v2 500M", "#9e7bb5", nt),
         ("Genos-m frozen", "#2b6cb0", {k: base[k][0] for k in tkeys})]
for j, (name, c, d) in enumerate(brows):
    for i, k in enumerate(tkeys):
        b.bar(i + (j - 2.5) * w, d[k], w, color=c, label=name if i == 0 else None)
b.set_xticks(range(3)); b.set_xticklabels(tkeys, fontsize=9.5)
b.set_ylim(0.5, 0.93)
b.set_ylabel("AUROC, 500 bp, frozen", fontsize=8.8)
b.set_title("B  500 bp baselines: NT-v2 500M stays below Genos-m", fontsize=10)
b.legend(fontsize=7.2, loc="upper right", ncol=2, framealpha=0.95)
b.grid(axis="y", alpha=0.25)

plt.tight_layout()
plt.savefig(OUT, dpi=220)
print("saved", OUT)
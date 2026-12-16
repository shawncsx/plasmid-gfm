#!/usr/bin/env python
"""汇总三个下游任务基线 + 跨属迁移 + 宿主可解码性 的四联图。"""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = "/path/to/plasmid_gfm_pilot"
TASKS = ["T1", "T2", "T3"]
NAMES = {"T1": "T1 IS boundary", "T2": "T2 ARG CDS", "T3": "T3 ARG boundary"}

probe = json.load(open(f"{ROOT}/results/task_probe.json"))
xfer = json.load(open(f"{ROOT}/results/xfer_genus.json"))
ctrl = json.load(open(f"{ROOT}/results/ctrl_xfer.json"))

fig, ax = plt.subplots(2, 2, figsize=(12, 9))

# A: in-genus vs cross-genus (L12 vs 4mer)
a = ax[0, 0]
w = 0.2
for i, t in enumerate(TASKS):
    l12 = ctrl["genus"][t]["L12"]
    m4 = ctrl["genus"][t]["4mer"]
    ing = l12["in"]; cross = np.mean([v for k, v in l12.items() if k != "in"])
    ing4 = m4["in"]; cross4 = np.mean([v for k, v in m4.items() if k != "in"])
    a.bar(i - 1.5 * w, ing, w, color="#2b6cb0", label="Genos-m L12 (in-genus)" if i == 0 else None)
    a.bar(i - 0.5 * w, cross, w, color="#90cdf4", label="Genos-m L12 (cross-genus)" if i == 0 else None)
    a.bar(i + 0.5 * w, ing4, w, color="#c05621", label="4-mer (in-genus)" if i == 0 else None)
    a.bar(i + 1.5 * w, cross4, w, color="#fbd38d", label="4-mer (cross-genus)" if i == 0 else None)
a.axhline(0.5, ls="--", c="grey", lw=1)
a.set_xticks(range(3)); a.set_xticklabels([NAMES[t] for t in TASKS], fontsize=9)
a.set_ylim(0.3, 1.02); a.set_ylabel("AUROC")
a.set_title("A  Train Klebsiella -> test other genera", fontsize=11)
a.legend(fontsize=7, loc="lower left", ncol=2)

# B: per target genus, mean over tasks
b = ax[0, 1]
genus = [k for k in ctrl["genus"]["T1"]["L12"] if k != "in"]
for name, color, mk in (("L12", "#2b6cb0", "o"), ("4mer", "#c05621", "s")):
    ys = [np.mean([ctrl["genus"][t][name].get(g, np.nan) for t in TASKS]) for g in genus]
    b.plot(range(len(genus)), ys, marker=mk, color=color, label=name)
b.axhline(0.5, ls="--", c="grey", lw=1)
b.set_xticks(range(len(genus)))
b.set_xticklabels([g[:11] for g in genus], rotation=30, ha="right", fontsize=8)
b.set_ylabel("mean AUROC over T1-T3"); b.set_ylim(0.35, 0.95)
b.set_title("B  Cross-genus transfer by target host genus", fontsize=11)
b.legend(fontsize=8)

# C: host decodability
c = ax[1, 0]
keys = ["gc", "4mer", "L6", "L12"]
vals = [ctrl["host"][k][0] for k in keys if k in ctrl["host"]]
errs = [ctrl["host"][k][1] for k in keys if k in ctrl["host"]]
labs = [k for k in keys if k in ctrl["host"]]
c.bar(range(len(vals)), vals, yerr=errs, color=["#a0aec0", "#c05621", "#63b3ed", "#2b6cb0"], capsize=3)
c.axhline(1 / 7, ls="--", c="grey", lw=1)
c.set_xticks(range(len(vals))); c.set_xticklabels(labs)
c.set_ylabel("balanced accuracy (7 genera)"); c.set_ylim(0, 1)
c.set_title("C  Host genus is decodable from a 500 bp window", fontsize=11)

# D: layer curves
d = ax[1, 1]
layers = ["L4", "L6", "L8", "L10", "L12"]
for t, color in zip(TASKS, ["#2b6cb0", "#2f855a", "#b7791f"]):
    ys = [probe[t][l][0] for l in layers]
    es = [probe[t][l][1] for l in layers]
    d.errorbar(range(len(layers)), ys, yerr=es, marker="o", capsize=3, color=color, label=NAMES[t])
d.set_xticks(range(len(layers))); d.set_xticklabels(layers)
d.set_ylim(0.5, 1.0); d.set_ylabel("AUROC (GroupKFold by plasmid)")
d.set_title("D  Frozen-embedding baseline by layer", fontsize=11)
d.legend(fontsize=8, loc="lower right")

plt.tight_layout()
plt.savefig(f"{ROOT}/results/task_figure.png", dpi=200)
print("saved task_figure.png")
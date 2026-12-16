#!/usr/bin/env python
"""最终对照图：同一批 7 个留出属上，冻结探针 / 监督微调（基座）/ 监督微调（边界预训练）三方对比。"""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = "/path/to/plasmid_gfm_pilot"
TASKS = ["T1", "T2", "T3"]
NAMES = {"T1": "T1 IS boundary", "T2": "T2 ARG CDS", "T3": "T3 ARG boundary"}
HOLD = ["Klebsiella", "Staphylococcus", "Enterococcus", "Levilactobacillus",
        "Acinetobacter", "Escherichia", "Borreliella"]


def load(p):
    return json.load(open(p)) if os.path.exists(p) else None


frozen = load(f"{ROOT}/results/lgout.json")
fig, axes = plt.subplots(1, 2, figsize=(12, 4.4))
labels = ["frozen L12", "SFT base", "SFT + boundary pretrain"]
colors = ["#2b6cb0", "#a0aec0", "#c05621"]

for ax, stat in zip(axes, ["mean", "min"]):
    xs = np.arange(3)
    w = 0.26
    for j, t in enumerate(TASKS):
        vals = []
        if frozen and t in frozen:
            per = frozen[t]["per_genus"]
            v = [per[g]["L12"][0] for g in HOLD if g in per]
            vals.append((np.mean(v) if stat == "mean" else np.min(v)) if v else np.nan)
        else:
            vals.append(np.nan)
        b = load(f"{ROOT}/results/clf_{t}_base.json")
        l = load(f"{ROOT}/results/clf_{t}_lora_run2.json")
        for d in (b, l):
            if d:
                v = [d[g][0] for g in HOLD if g in d]
                vals.append((np.mean(v) if stat == "mean" else np.min(v)) if v else np.nan)
            else:
                vals.append(np.nan)
        pos = xs + (j - 1) * (w + 0.04)
        for k, (val, c) in enumerate(zip(vals, colors)):
            ax.bar(pos[k], 0 if np.isnan(val) else val, w, color=c,
                   label=labels[k] if j == 0 else None)
        ax.text(xs[j], 0.03, NAMES[t], rotation=90, ha="center", va="bottom", fontsize=7, alpha=0.6)
    ax.axhline(0.5, ls="--", c="grey", lw=1)
    ax.set_xticks(xs); ax.set_xticklabels(["", "", ""])
    ax.set_ylim(0.3, 1.0)
    ax.set_ylabel(f"AUROC on 7 held-out genera ({stat})")
    ax.set_title(f"{'Mean' if stat == 'mean' else 'Worst genus'} across held-out genera", fontsize=10)
    ax.legend(fontsize=7, loc="lower right")

plt.tight_layout()
plt.savefig(f"{ROOT}/results/final_figure.png", dpi=200)
print("saved")
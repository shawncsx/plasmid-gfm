#!/usr/bin/env python
"""2kb 留一属图（每属一窗）：
上排：冻结 2kb (x) vs v4 2kb 两种子均值 (y) 散点，对角线=无变化；
下排：按冻结 AUROC 排序的逐属折线（冻结蓝 / v4 橙），显示最差属。
"""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = "/path/to/plasmid_gfm_pilot/results"
TASKS = [("t1w", "T1 IS boundary"), ("t2w", "T2 ARG CDS"), ("t3w", "T3 ARG boundary")]

fig, axes = plt.subplots(2, 3, figsize=(16, 9))
for j, (t, name) in enumerate(TASKS):
    fz = json.load(open(f"{ROOT}/lgout_{t}_2k.json"))["per_genus"]
    v4 = json.load(open(f"{ROOT}/lgout_{t}_v4.json"))["per_genus"]
    s1 = json.load(open(f"{ROOT}/lgout_{t}_v4s1.json"))["per_genus"]
    gs = sorted(fz)
    x = np.array([fz[g]["auc"] for g in gs])
    y = np.array([(v4[g]["auc"] + s1[g]["auc"]) / 2 for g in gs])
    yerr = np.array([abs(v4[g]["auc"] - s1[g]["auc"]) / 2 for g in gs])

    ax = axes[0, j]
    ax.scatter(x, y, s=26, color="#2b6cb0", alpha=0.85)
    lo, hi = 0.3, 1.0
    ax.plot([lo, hi], [lo, hi], "--", color="grey", lw=1)
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
    ax.set_xlabel("frozen L12 AUROC (2 kb)")
    if j == 0: ax.set_ylabel("v4 L12 AUROC (2 kb, 2-seed mean)")
    i0 = int(np.argmin(y))
    ax.annotate(gs[i0], (x[i0], y[i0]), textcoords="offset points", xytext=(4, -10), fontsize=8)
    ax.set_title(f"{name}  (n={len(gs)} genera; Δmean {np.mean(y)-np.mean(x):+.3f}, "
                 f"Δmin {np.min(y)-np.min(x):+.3f})", fontsize=10)
    ax.grid(alpha=0.25)

    ax = axes[1, j]
    order = np.argsort(x)
    xs = np.arange(len(gs))
    ax.plot(xs, x[order], "o-", color="#2b6cb0", ms=5, label="frozen 2 kb")
    ax.errorbar(xs, y[order], yerr=yerr[order], fmt="s-", color="#c05621", ms=5,
                capsize=2, lw=1.2, label="v4 2 kb (2 seeds)")
    ax.axhline(0.5, ls="--", c="grey", lw=1)
    ax.set_xticks(xs)
    ax.set_xticklabels([gs[i] for i in order], rotation=62, ha="right", fontsize=6.5)
    ax.set_ylim(0.25, 1.02)
    ax.grid(alpha=0.25)
    if j == 0:
        ax.set_ylabel("AUROC on held-out genus")
        ax.legend(fontsize=8)
plt.suptitle("Leave-one-genus-out at 2 kb (frozen vs scale-matched adaptation)", fontsize=13)
plt.tight_layout()
plt.savefig(f"{ROOT}/lgout_2k_figure.png", dpi=200)
print("saved lgout_2k_figure.png")
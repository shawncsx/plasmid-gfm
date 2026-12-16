"""第二标注源（CARD）图：A 关键词命中 CARD 确认率；B CARD 定义任务上的三种模型。"""
import json
import os
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(os.environ.get("PLASMID_GFM_ROOT", Path(__file__).resolve().parents[1]))
R = ROOT / "results"
OUT = ROOT / "figures" / "card_second_source.png"


def J(n):
    return json.load(open(R / n, encoding="utf-8"))


# keyword -> (n, confirmed)
kw = [("cat", 1226, 0), ("erm", 596, 18), ("pbp", 31, 1), ("sul", 104, 17), ("bla", 107, 33),
      ("tet", 166, 56), ("aminoglycoside", 173, 84), ("beta-lactamase", 173, 131),
      ("vancomycin", 19, 16), ("mcr", 12, 10), ("tem-", 31, 28), ("kpc", 36, 35)]
kw = kw[::-1]

fig, ax = plt.subplots(1, 2, figsize=(13.4, 4.8), gridspec_kw={"width_ratios": [1.0, 1.25]})

a = ax[0]
y = np.arange(len(kw))
rate = [c / n for _, n, c in kw]
cols = ["#9ecae1" if r >= 0.5 else "#d9d9d9" for r in rate]
a.barh(y, rate, color=cols, alpha=0.95)
for i, ((k, n, c), r) in enumerate(zip(kw, rate)):
    a.text(max(r, 0.02) + 0.02, i, f"{r:.2f}  (n={n:,})", va="center", fontsize=7.3)
a.set_yticks(y); a.set_yticklabels([k for k, _, _ in kw], fontsize=8.2)
a.set_xlim(0, 1.35); a.set_xlabel("fraction of keyword-positive CDS confirmed by CARD (coverage >= 50%)", fontsize=8.2)
a.set_title("A  Keyword ARG labels vs CARD: substring false positives", fontsize=10)
a.axvline(0.5, color="grey", lw=0.6, ls=":")
a.grid(axis="x", alpha=0.25)

b = ax[1]
tasks = [("t2c", "T2c  ARG CDS (CARD)"), ("t3c", "T3c  ARG boundary (CARD)")]
models = [("base", "frozen", "#8c8c8c"), ("lora4", "v4 unfiltered", "#e69138"),
          ("lora4filt", "v4 genus-filtered", "#3d8f6b")]
w = 0.25
for j, (k, name, c) in enumerate(models):
    for i, (t, lab) in enumerate(tasks):
        d = J(f"{t}_{k}_L12.json")
        b.bar(i + (j - 1) * w, d["mean"], w, color=c, label=name if i == 0 else None)
        b.plot(i + (j - 1) * w, d["min"], marker="_", color="k", ms=9, mew=2)
        b.text(i + (j - 1) * w, d["mean"] + 0.008, f"{d['mean']:.3f}", ha="center", fontsize=6.8)
b.set_xticks(range(2)); b.set_xticklabels([l for _, l in tasks], fontsize=8.8)
b.set_ylim(0.55, 0.95); b.set_ylabel("AUROC (2 kb, 5 eligible holdout genera)", fontsize=8.6)
b.set_title("B  CARD-defined ARG tasks: mean (bar) and worst genus (tick)", fontsize=10)
b.legend(fontsize=7.3, loc="upper right", ncol=1, framealpha=0.95)
b.grid(axis="y", alpha=0.25)

plt.tight_layout()
plt.savefig(OUT, dpi=220)
print("saved", OUT)
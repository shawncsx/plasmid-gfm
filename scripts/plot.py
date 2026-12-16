#!/usr/bin/env python
"""pilot 结果图：PCA 两视角 + 逐层曲线 + 方法对比。"""
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

ROOT = "/path/to/plasmid_gfm_pilot"
plt.rcParams["font.size"] = 9

df = pd.read_csv(f"{ROOT}/data/windows.tsv", sep="\t")
emb = np.load(f"{ROOT}/results/emb_mid.npy")
Z = StandardScaler().fit_transform(emb)
pcs = PCA(n_components=2).fit_transform(Z)
r = json.load(open(f"{ROOT}/results/probe3_results.json"))
ls = json.load(open(f"{ROOT}/results/layer_sweep.json"))

fig = plt.figure(figsize=(13.2, 3.3))
ax1 = fig.add_subplot(1, 4, 1)
for lab, c in (("plasmid", "#d1495b"), ("chromosome", "#2e6f95")):
    m = (df.label == lab).values
    ax1.scatter(pcs[m, 0], pcs[m, 1], s=2.5, alpha=0.4, c=c, label=lab, linewidths=0)
ax1.set_title("Genos-m L6, by replicon", fontsize=9)
ax1.set_xlabel("PC1"); ax1.set_ylabel("PC2")
ax1.legend(markerscale=5, frameon=False, fontsize=7.5, loc="upper right")

ax2 = fig.add_subplot(1, 4, 2)
sc = ax2.scatter(pcs[:, 0], pcs[:, 1], s=2.5, c=df.gc, cmap="viridis", alpha=0.55, linewidths=0)
ax2.set_title("same embedding, by GC", fontsize=9)
ax2.set_xlabel("PC1")
cb = fig.colorbar(sc, ax=ax2, fraction=0.046, pad=0.02); cb.set_label("GC", fontsize=7.5)
cb.ax.tick_params(labelsize=6.5)

ax3 = fig.add_subplot(1, 4, 3)
ks = list(range(1, 13))
ax3.plot(ks, [ls[f"L{k}"]["real"] for k in ks], "-o", ms=3, c="#3f7d20", label="real")
ax3.plot(ks, [ls[f"L{k}"]["shuf"] for k in ks], "-s", ms=3, c="#c9a227", label="dinuc-shuffled")
ax3.axhline(0.5, ls=":", c="k", lw=0.8)
ax3.set_xlabel("layer"); ax3.set_ylabel("AUROC")
ax3.set_title("layer sweep", fontsize=9)
ax3.set_ylim(0.45, 0.95)
ax3.legend(frameon=False, fontsize=7)

ax4 = fig.add_subplot(1, 4, 4)
vals = [
    ("GC only", 0.602),
    ("4-mer", r["full"]["kmer4"]["auroc"]),
    ("shuffled", r["full"]["shuf_mid"]["auroc"]),
    ("Genos L12", r["full"]["last"]["auroc"]),
    ("Genos L6", r["full"]["mid"]["auroc"]),
    ("L6, GC-matched", r["matched"]["mid"]["auroc"]),
]
cols = ["#9aa5b1", "#9aa5b1", "#c9a227", "#3f7d20", "#3f7d20", "#3f7d20"]
ax4.barh(range(len(vals)), [v[1] for v in vals], color=cols)
ax4.set_yticks(range(len(vals))); ax4.set_yticklabels([v[0] for v in vals], fontsize=7.2)
ax4.axvline(0.5, ls=":", c="k", lw=0.8)
ax4.set_xlim(0.45, 1.0); ax4.set_xlabel("AUROC (grouped CV)")
ax4.set_title("plasmid vs chromosome", fontsize=9)
for i, v in enumerate(vals):
    ax4.text(v[1] + 0.008, i, f"{v[1]:.2f}", va="center", fontsize=6.8)

fig.tight_layout()
fig.savefig(f"{ROOT}/results/pilot_figure.png", dpi=220)
print("saved")
"""图：属过滤（严格零样本）v4 vs 未过滤 v4 vs 冻结（27/7 均值+最差属；宽口径按零样本/语料内拆分）。"""
import json, os, numpy as np
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def fmt3(v):
    return str(Decimal(str(round(float(v), 10))).quantize(Decimal("0.001"), rounding=ROUND_HALF_UP))

ROOT = Path(os.environ.get("PLASMID_GFM_ROOT", Path(__file__).resolve().parents[1]))
R = ROOT / "results"
OUT = ROOT / "figures" / "filtered_zero_shot.png"

def J(n):
    return json.load(open(R / n))

H7 = set(["Klebsiella", "Staphylococcus", "Enterococcus", "Levilactobacillus",
          "Acinetobacter", "Escherichia", "Borreliella"])
TASKS = ["t1w", "t2w", "t3w"]
NAMES = {"t1w": "T1 IS boundary", "t2w": "T2 ARG CDS", "t3w": "T3 ARG boundary"}

def mean_seed(ds, k):
    return float(np.mean([d[k] for d in ds]))

rows = {}
for t in TASKS:
    base = J(f"{t}_base_L12.json") if t != "t3w" else J(f"{t}_L12.json")
    un = [J(f"{t}_v4_L12.json"), J(f"{t}_v4s1_L12.json")]
    fi = [J(f"{t}_v4filt_L12.json"), J(f"{t}_v4filt_s1_L12.json")]
    rows[t] = dict(base=(base["mean"], base["min"]),
                   un=(mean_seed(un, "mean"), mean_seed(un, "min")),
                   fi=(mean_seed(fi, "mean"), mean_seed(fi, "min")))

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 4.6), gridspec_kw={"width_ratios": [1.35, 1]})

# --- panel A ---
x = np.arange(3); w = 0.26
cols = {"base": "#8c8c8c", "un": "#e69138", "fi": "#3d8f6b"}
labs = {"base": "frozen", "un": "v4 unfiltered", "fi": "v4 genus-filtered"}
for i, k in enumerate(["base", "un", "fi"]):
    m = [rows[t][k][0] for t in TASKS]
    mn = [rows[t][k][1] for t in TASKS]
    ax1.bar(x + (i - 1) * w, m, w * 0.92, color=cols[k], label=labs[k], alpha=0.9)
    ax1.scatter(x + (i - 1) * w, mn, marker="_", s=260, linewidths=2.2, color="black", zorder=5)
ax1.set_xticks(x); ax1.set_xticklabels([NAMES[t] for t in TASKS])
ax1.set_ylim(0.60, 1.06); ax1.set_ylabel("AUROC (2 kb, 27/7 split)")
ax1.set_title("A. 2 kb leave-7-genus-out: mean (bar) and worst genus (tick)")
ax1.legend(fontsize=7.5, loc="upper left", ncol=3, framealpha=0.95,
           handlelength=1.2, columnspacing=1.0)
ax1.grid(axis="y", alpha=0.3)
for i, t in enumerate(TASKS):
    for j, k in enumerate(["base", "un", "fi"]):
        v = rows[t][k][0]
        ax1.text(x[i] + (j - 1) * w, v + 0.006, fmt3(v), ha="center", fontsize=6.5)
    for j, k in enumerate(["base", "un", "fi"]):
        v = rows[t][k][1]
        ax1.text(x[i] + (j - 1) * w, v - 0.022, fmt3(v), ha="center", fontsize=6.0, color="white")

# --- panel B ---
deltas, labels = [], []
for t in TASKS:
    b = J(f"lgout_{t}_2k.json")["per_genus"]
    f = [J(f"lgout_{t}_v4filt.json")["per_genus"], J(f"lgout_{t}_v4filt_s1.json")["per_genus"]]
    for nm, cond in [("zero-shot genera", lambda g: g in H7), ("genera in corpus", lambda g: g not in H7)]:
        gg = [g for g in b if cond(g)]
        if not gg:
            continue
        bm = np.mean([b[g]["auc"] for g in gg])
        fm = np.mean([np.mean([x[g]["auc"] for g in gg]) for x in f])
        deltas.append(fm - bm); labels.append(f"{NAMES[t].split()[0]} {nm}")
y = np.arange(len(labels))
c = ["#3d8f6b" if d > 0 else "#b04a4a" for d in deltas]
ax2.barh(y, deltas, color=c, alpha=0.9)
ax2.axvline(0, color="black", lw=0.8)
ax2.set_yticks(y); ax2.set_yticklabels(labels, fontsize=8)
ax2.invert_yaxis()
ax2.set_xlabel("Δ mean AUROC (genus-filtered v4 − frozen), wide protocol 2 kb")
ax2.set_title("B. Wide LOO: gain only for genera in the corpus", fontsize=10.5)
for i, d in enumerate(deltas):
    ax2.text(d + (0.002 if d > 0 else -0.002), i, f"{d:+.3f}", va="center",
             ha="left" if d > 0 else "right", fontsize=7.5)
ax2.set_xlim(-0.05, 0.12)
ax2.grid(axis="x", alpha=0.3)

plt.tight_layout()
plt.savefig(OUT, dpi=200)
print("saved", OUT)
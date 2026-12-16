"""v0.7 new-checks figure: 4 panels (P0-1 clean subsets, GENERanno, T1m, P0-2 temporal)."""
import json
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.environ.get("PLASMID_GFM_ROOT", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
R = os.path.join(ROOT, "results")
OUT = os.path.join(ROOT, "figures", "v07_new_checks.png")


def J(fn):
    return json.load(open(os.path.join(R, fn), encoding="utf-8"))


def find_temp(t, m):
    for fn in (f"temporal_temporal_{t}_{m}.json", f"temporal_{t}_{m}.json"):
        p = os.path.join(R, fn)
        if os.path.exists(p):
            return J(fn)
    raise FileNotFoundError((t, m))


fig, axs = plt.subplots(2, 2, figsize=(13.2, 8.4))
plt.rcParams.update({"font.size": 8.5})

# ---- A: P0-1 clean subsets, delta mean vs frozen ----
ax = axs[0, 0]
p01 = J("p0_1_clean_hold7.json")["results"]
tasks = ["t1w", "t2w", "t3w"]
tlab = ["T1", "T2", "T3"]
groups = [("clean_rep", "v4"), ("clean_rep", "v4filt"), ("clean_all", "v4"), ("clean_all", "v4filt")]
names = ["clean_rep · v4", "clean_rep · filtered", "clean_all · v4", "clean_all · filtered"]
cols = ["#e69138", "#3d8f6b", "#c27c1b", "#2f6f54"]
w = 0.2
for j, ((sub, kind), nm, c) in enumerate(zip(groups, names, cols)):
    for i, t in enumerate(tasks):
        d = p01[sub][t]["methods"]
        fz = d["frozen"]["mean"]
        if kind == "v4":
            val = np.mean([d["v4_s0"]["mean"], d["v4_s1"]["mean"]])
        else:
            val = np.mean([d["v4filt_s0"]["mean"], d["v4filt_s1"]["mean"]])
        dv = val - fz
        ax.bar(i + (j - 1.5) * w, dv, w, color=c, label=nm if i == 0 else None)
        ax.text(i + (j - 1.5) * w, dv + (0.004 if dv >= 0 else -0.012), f"{dv:+.3f}", ha="center", fontsize=6.0)
ax.axhline(0, color="k", lw=0.8)
ax.set_ylim(-0.035, 0.145)
ax.set_xticks(range(3)); ax.set_xticklabels(tlab)
ax.set_ylabel("Δ mean AUROC vs frozen (27/7)")
ax.set_title("A  P0-1: v4 gain after removing GTDB-matched plasmids", fontsize=9.5)
ax.legend(fontsize=6.3, ncol=2, loc="upper left", framealpha=0.95)
ax.grid(axis="y", alpha=0.25)

# ---- B: GENERanno vs Genos-m ----
ax = axs[0, 1]
fz = J("frozen_hold7.json")
brows = []
gen27, genw, g27, gw = [], [], [], []
for i, t in enumerate(["T1", "T2", "T3"]):
    tk = t.lower() + "w"
    gen27.append(fz[t]["_mean"])
    g27.append(J(f"layer_select_generanno_{tk}.json")["selected_by_validation"]["holdout_mean"])
    genw.append(J(f"lgout_{tk}_2k.json")["summary"]["mean"])
    gw.append(J(f"lgout_generanno_{tk}.json")["summary"]["mean"])
w = 0.2
series = [("Genos-m 27/7", gen27, "#2b6cb0"), ("GENERanno 27/7", g27, "#6baed6"),
          ("Genos-m wide", genw, "#225ea8"), ("GENERanno wide", gw, "#9ecae1")]
for j, (nm, vals, c) in enumerate(series):
    for i in range(3):
        ax.bar(i + (j - 1.5) * w, vals[i], w, color=c, label=nm if i == 0 else None,
               hatch="//" if "wide" in nm else None, edgecolor="white")
        ax.text(i + (j - 1.5) * w, vals[i] + 0.006, f"{vals[i]:.3f}", ha="center", fontsize=6.0)
ax.set_xticks(range(3)); ax.set_xticklabels(tlab)
ax.set_ylim(0.6, 1.0)
ax.set_ylabel("Frozen-probe mean AUROC (2 kb)")
ax.set_title("B  P1-4: active-parameter-matched GENERanno (0.5B dense)", fontsize=9.5)
ax.legend(fontsize=6.8, ncol=2, loc="upper left", framealpha=0.95)
ax.grid(axis="y", alpha=0.25)

# ---- C: T1m mobileOG-db ----
ax = axs[1, 0]
t1m_files = [("frozen", "t1m_base_L12.json"), ("v4 s0", "t1m_v4_L12.json"), ("v4 s1", "t1m_v4_s1_L12.json"),
             ("filt s0", "t1m_v4filt_L12.json"), ("filt s1", "t1m_v4filt_s1_L12.json")]
vals = [(nm, J(fn)["mean"], J(fn)["min"]) for nm, fn in t1m_files]
cols = ["#8c8c8c", "#e69138", "#f0b35a", "#3d8f6b", "#6bb091"]
for j, (nm, mean, mn) in enumerate(vals):
    ax.bar(j, mean, 0.68, color=cols[j])
    ax.plot(j, mn, marker="_", color="k", ms=10, mew=2)
    ax.text(j, mean + 0.006, f"{mean:.3f}", ha="center", fontsize=7)
    ax.text(j, mn - 0.024, f"{mn:.3f}", ha="center", fontsize=6.3)
ax.set_xticks(range(len(vals))); ax.set_xticklabels([v[0] for v in vals])
ax.set_ylim(0.65, 1.0)
ax.set_ylabel("AUROC (2 kb, 27/7, mobileOG labels)")
ax.set_title("C  P1-5: T1 rebuilt from mobileOG-db (mean / worst genus)", fontsize=9.5)
ax.grid(axis="y", alpha=0.25)

# ---- D: P0-2 temporal holdout ----
ax = axs[1, 1]
mnames = [("frozen", "base", "#8c8c8c"), ("v4", "v4", "#e69138"), ("filtered", "v4filt", "#3d8f6b")]
w = 0.25
for j, (nm, m, c) in enumerate(mnames):
    for i, t in enumerate(tasks):
        d = find_temp(t, m)
        mean = d["summary"]["mean"]; mn = d["summary"]["min"]
        ax.bar(i + (j - 1) * w, mean, w, color=c, label=nm if i == 0 else None)
        ax.plot(i + (j - 1) * w, mn, marker="_", color="k", ms=7, mew=1.5)
        ax.text(i + (j - 1) * w, mean + 0.006, f"{mean:.3f}", ha="center", fontsize=6.0)
ax.set_xticks(range(3)); ax.set_xticklabels(tlab)
ax.set_ylim(0.55, 1.02)
ax.set_ylabel("AUROC (2 kb, temporal holdout)")
ax.set_title("D  P0-2: post-cutoff plasmids (mean / worst genus)", fontsize=9.5)
ax.legend(fontsize=6.8, loc="lower right", framealpha=0.95)
ax.grid(axis="y", alpha=0.25)

plt.tight_layout()
plt.savefig(OUT, dpi=220)
print("saved", OUT)
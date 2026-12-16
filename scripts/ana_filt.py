import json, numpy as np
from pathlib import Path

R = Path(r"D:\shawn\git\GFM-map\plasmid-gfm\results")
HOLD = ["Klebsiella", "Staphylococcus", "Enterococcus", "Levilactobacillus",
        "Acinetobacter", "Escherichia", "Borreliella"]
TASKS = ["t1w", "t2w", "t3w"]

def load(name):
    return json.load(open(R / name))

print("=" * 30, "27/7 (2kb L12)", "=" * 30)
for t in TASKS:
    base = load(f"{t}_base_L12.json") if t != "t3w" else load(f"{t}_L12.json")
    v40 = load(f"{t}_v4_L12.json"); v41 = load(f"{t}_v4s1_L12.json")
    f0 = load(f"{t}_v4filt_L12.json"); f1 = load(f"{t}_v4filt_s1_L12.json")
    rows = {"base": base, "v4 s0": v40, "v4 s1": v41, "filt s0": f0, "filt s1": f1}
    print(f"\n[{t}]")
    for k, d in rows.items():
        print(f"  {k:8s} mean {d['mean']:.3f} min {d['min']:.3f}  " +
              " ".join(f"{g[:6]}={d.get(g, float('nan')):.3f}" for g in HOLD))
    # paired per genus
    for tag, d in [("v4 s0", v40), ("v4 s1", v41), ("filt s0", f0), ("filt s1", f1)]:
        dl = [d[g] - base[g] for g in HOLD]
        print(f"  {tag} vs base: per-genus delta " + " ".join(f"{x:+.3f}" for x in dl) +
              f" | mean delta {np.mean(dl):+.3f}")

print()
print("=" * 30, "wide leave-one-genus-out (2kb)", "=" * 30)
for t in TASKS:
    base = load(f"lgout_{t}_2k.json")["summary"]
    se = {}
    for k, f in [("v3", f"lgout_{t}_v3.json"), ("v4 s0", f"lgout_{t}_v4.json"),
                 ("v4 s1", f"lgout_{t}_v4s1.json"), ("filt s0", f"lgout_{t}_v4filt.json"),
                 ("filt s1", f"lgout_{t}_v4filt_s1.json")]:
        d = load(f); se[k] = d["summary"]
        print(f"[{t}] {k:8s} n={d['n_genera']:2d} mean {d['summary']['mean']:.3f} std {d['summary']['std']:.3f} "
              f"min {d['summary']['min']:.3f} ({d['summary']['worst']})")
    print(f"[{t}] {'base':8s} n={load(f'lgout_{t}_2k.json')['n_genera']:2d} mean {base['mean']:.3f} std {base['std']:.3f} min {base['min']:.3f} ({base['worst']})")
    # paired deltas per genus vs base
    b = load(f"lgout_{t}_2k.json")["per_genus"]
    for k, f in [("v4 s0", f"lgout_{t}_v4.json"), ("v4 s1", f"lgout_{t}_v4s1.json"),
                 ("filt s0", f"lgout_{t}_v4filt.json"), ("filt s1", f"lgout_{t}_v4filt_s1.json")]:
        d = load(f)["per_genus"]
        common = [g for g in d if g in b]
        dl = np.array([d[g]["auc"] - b[g]["auc"] for g in common])
        print(f"   {k} paired common={len(common)}: dmean {dl.mean():+.3f} better {int((dl>0).sum())}/{len(dl)}")
    print()
#!/usr/bin/env python
"""汇总 2kb 留一属结果，并与 500bp 同属子集对齐比较。"""
import json, os
import numpy as np
R = "/path/to/plasmid_gfm_pilot/results"

def summ(d):
    pg = d["per_genus"]; k = list(pg)
    v = [pg[g]["auc"] for g in k]
    w = min(k, key=lambda g: pg[g]["auc"])
    return len(k), np.mean(v), np.std(v), min(v), w

print("=== 2kb leave-one-genus-out ===")
for t in ["t1w", "t2w", "t3w"]:
    for tag in ["2k", "v3", "v4", "v4s1"]:
        f = f"{R}/lgout_{t}_{tag}.json"
        if not os.path.exists(f):
            print(t, tag, "MISSING"); continue
        d = json.load(open(f))
        n, m, s, mn, w = summ(d)
        print(f"{t} {tag:5s} genera={n} mean={m:.3f} sd={s:.3f} min={mn:.3f} ({w})")

print("\n=== paired vs 500bp frozen on common genus ===")
base = json.load(open(f"{R}/lgout.json"))
for t, k500 in [("t1w", "T1"), ("t2w", "T2"), ("t3w", "T3")]:
    d2 = json.load(open(f"{R}/lgout_{t}_2k.json"))
    common = sorted(set(d2["per_genus"]) & set(base[k500]["per_genus"]))
    a = [base[k500]["per_genus"][g]["L12"][0] for g in common]
    b = [d2["per_genus"][g]["auc"] for g in common]
    print(f"{t}: common={len(common)}  500bp={np.mean(a):.3f}  2kb={np.mean(b):.3f}  delta={np.mean(b)-np.mean(a):+.3f}")
    # paired per-genus delta
    dd = sorted(zip(common, b, a), key=lambda x: x[2])
    print("   worst 3 by 500bp:", [(g, round(x,3), round(y,3)) for g,x,y in dd[:3]])
    print("   biggest drops 2kb-500bp:", [(g, round(y-x,3)) for g,x,y in sorted(zip(common, a, b), key=lambda z: z[2]-z[1])[:3]])
    print("   biggest gains:", [(g, round(y-x,3)) for g,x,y in sorted(zip(common, a, b), key=lambda z: z[2]-z[1])[-3:]])
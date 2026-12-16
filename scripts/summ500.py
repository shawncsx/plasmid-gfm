import json, os
R = "/path/to/plasmid_gfm_pilot/results"
base = json.load(open(f"{R}/lgout.json"))
print("500bp wide LOO (L12): mean / min (worst)")
for t, T in [("T1", "T1"), ("T2", "T2"), ("T3", "T3")]:
    s = base[T]["summary"]["L12"]
    row = [f"frozen {s[0]:.3f}/{s[2]:.3f}({s[3]})"]
    for tag, fn in [("v3s0", f"lgout500_v3_{t}.json"), ("v3s1", f"lgout500_v3s1_{t}.json")]:
        if os.path.exists(f"{R}/{fn}"):
            d = json.load(open(f"{R}/{fn}"))
            l = d["summary"]["L12"]
            row.append(f"{tag} {l[0]:.3f}/{l[2]:.3f}({l[3]})")
        else:
            row.append(f"{tag} MISSING")
    print(T, " | ".join(row))
# paired common genus delta for v3s0 / v3s1 vs frozen
print("\npaired delta vs frozen (same genus):")
for t, T in [("T1","T1"),("T2","T2"),("T3","T3")]:
    for tag, fn in [("v3s0", f"lgout500_v3_{t}.json"), ("v3s1", f"lgout500_v3s1_{t}.json")]:
        if not os.path.exists(f"{R}/{fn}"): continue
        v3 = json.load(open(f"{R}/{fn}"))["per_genus"]
        gs = [g for g in v3 if g in base[T]["per_genus"]]
        import numpy as np
        d = [v3[g]["L12"][0] - base[T]["per_genus"][g]["L12"][0] for g in gs]
        imp = sum(1 for x in d if x > 0)
        print(t, tag, "n=%d mean_delta=%+.3f improved %d/%d" % (len(gs), np.mean(d), imp, len(gs)))
import json
R = "/path/to/plasmid_gfm_pilot/results"
for t in ["t3w", "t2w", "t1w"]:
    fz = json.load(open(f"{R}/lgout_{t}_2k.json"))["per_genus"]
    v4 = json.load(open(f"{R}/lgout_{t}_v4.json"))["per_genus"]
    v41 = json.load(open(f"{R}/lgout_{t}_v4s1.json"))["per_genus"]
    print("==", t)
    for g in sorted(fz, key=lambda g: fz[g]["auc"])[:4]:
        print("  cold:", g, round(fz[g]["auc"], 3), "v4", round(v4[g]["auc"], 3), "v4s1", round(v41[g]["auc"], 3))
    # count improved
    imp = sum(1 for g in fz if (v4[g]["auc"] + v41[g]["auc"]) / 2 > fz[g]["auc"])
    print("  improved genera:", imp, "/", len(fz))
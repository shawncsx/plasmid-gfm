import json, collections
R = "/path/to/plasmid_gfm_pilot"
HOLD = ["Klebsiella", "Staphylococcus", "Enterococcus", "Levilactobacillus", "Acinetobacter", "Escherichia", "Borreliella"]
acc2g = {}
for l in open(f"{R}/data2/meta_plasmids.jsonl"):
    d = json.loads(l); h = d.get("header", "").split()
    acc2g[d["accession"]] = h[1] if len(h) > 1 else "NA"
feats = json.load(open(f"{R}/data2/features/features2.json"))
accs = [k.replace("ref|", "").strip("|") for k in feats]
g = collections.Counter(acc2g.get(a, "NA") for a in accs)
print("annotated", len(accs), "genera", len(g))
print("hold:", {k: g.get(k, 0) for k in HOLD}, "sum", sum(g.get(k, 0) for k in HOLD))
print("top8", g.most_common(8))
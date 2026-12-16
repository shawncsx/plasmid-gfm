import json, collections
R = "/path/to/plasmid_gfm_pilot"
HOLD = ["Klebsiella", "Staphylococcus", "Enterococcus", "Levilactobacillus", "Acinetobacter", "Escherichia", "Borreliella"]
acc2g = {}
for l in open(f"{R}/data2/meta_plasmids.jsonl"):
    d = json.loads(l)
    h = d.get("header", "").split()
    acc2g[d["accession"]] = h[1] if len(h) > 1 else "NA"
print("meta plasmids", len(acc2g), "genera", len(set(acc2g.values())))
cnt = collections.Counter(acc2g.values())
print("top5", cnt.most_common(5))
print("hold genera counts:", {g: cnt.get(g, 0) for g in HOLD}, "total hold:", sum(cnt.get(g, 0) for g in HOLD))

# 统计 plasmids.fasta 中（有注释的）质粒数量及其属
names = []
for line in open(f"{R}/data2/plasmids.fasta"):
    if line.startswith(">"):
        names.append(line[1:].split()[0])
print("plasmids.fasta seqs", len(names))
inmeta = [a for a in names if a in acc2g]
print("in meta", len(inmeta))
h = collections.Counter(acc2g[a] for a in inmeta)
print("hold in plasmids.fasta:", {g: h.get(g, 0) for g in HOLD}, "total", sum(h.get(g, 0) for g in HOLD))
# 检查 chromosomes 是否被 v3 使用：只打印文件清单
import os
print([f for f in os.listdir(f"{R}/data2") if "chrom" in f.lower() or "fasta" in f.lower()])
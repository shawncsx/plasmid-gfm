import json
ROOT = "/path/to/plasmid_gfm_pilot"
f = json.load(open(f"{ROOT}/data2/features/features.json"))
print("n feats records", len(f))
ks = list(f)[:5]
print("sample keys", ks)
print("sample feats", f[ks[0]][:5] if ks else None)

n = 0
hit = 0
pts = 0
for line in open(f"{ROOT}/data2/plasmids.fasta"):
    if line.startswith(">"):
        n += 1
        acc = line[1:].split()[0]
        if acc in f:
            hit += 1
print("plasmids", n, "hit", hit)

# 打印一个命中记录的首尾特征
for line in open(f"{ROOT}/data2/plasmids.fasta"):
    if line.startswith(">"):
        acc = line[1:].split()[0]
        if acc in f:
            print(acc, "features", len(f[acc]), f[acc][:3])
            break
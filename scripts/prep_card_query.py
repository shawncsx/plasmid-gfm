#!/usr/bin/env python
"""抽出 features2 中注释的 1,414 条质粒序列，供 CARD blastx 用。"""
import json

ROOT = "/path/to/plasmid_gfm_pilot"
raw = json.load(open(f"{ROOT}/data2/features/features2.json"))
keep = {k.replace("ref|", "").strip("|") for k in raw}
out = open(f"{ROOT}/card/query_plasmids.fasta", "w")
n = 0
name, buf = None, []


def flush():
    global name, buf, n
    if name is not None and name.split()[0] in keep:
        out.write(">" + name.split()[0] + "\n" + "".join(buf).upper() + "\n")
        n += 1


for line in open(f"{ROOT}/data2/plasmids.fasta"):
    if line.startswith(">"):
        flush()
        name, buf = line[1:].strip(), []
    else:
        buf.append(line.strip())
flush()
out.close()
print("wrote", n)
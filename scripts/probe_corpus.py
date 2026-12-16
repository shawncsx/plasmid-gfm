import json

ROOT = "/path/to/plasmid_gfm_pilot"
feats = json.load(open(f"{ROOT}/data2/features/features2.json"))
print("features entries", len(feats))
names = set()
for line in open(f"{ROOT}/data2/plasmids.fasta"):
    if line.startswith(">"):
        names.add(line[1:].split()[0])
acc = set(k.replace("ref|", "").strip("|") for k in feats)
print("seqs", len(names), "with feat", len(names & acc))

# how many pass the maxlen>512+50 filter and WinDS item count for n=701 random subsets
import random
seqs = list(names)
meta = {}
for line in open(f"{ROOT}/data2/meta_plasmids.jsonl"):
    d = json.loads(line)
    hd = d.get("header", "").split()
    meta[d["accession"]] = hd[1] if len(hd) > 1 else "NA"
hold = {"Klebsiella", "Staphylococcus", "Enterococcus", "Levilactobacillus",
        "Acinetobacter", "Escherichia", "Borreliella"}
kept = [a for a in seqs if a in acc and meta.get(a) not in hold]
print("annotated", len(names & acc), "after hold filter", len(kept))
for tag, rng in [("seed0", random.Random(0)), ("subset42", random.Random(42))]:
    arr = list(names)
    rng.shuffle(arr)
    sub = arr[:701]
    sub = [a for a in sub if a in acc]
    print(tag, "subset annotated", len(sub))
import json
import random
import sys

sys.path.insert(0, "/path/to/plasmid_gfm_pilot/scripts")
import train_lora_v3 as T

ROOT = T.ROOT
seqs = list(T.read_fasta(f"{ROOT}/data2/plasmids.fasta"))
sites = T.load_sites(f"{ROOT}/data2/features/features2.json")
seqs = [(a.split()[0], s) for a, s in seqs if a.split()[0] in sites]
print("annotated seqs", len(seqs))
meta = {}
for line in open(f"{ROOT}/data2/meta_plasmids.jsonl"):
    d = json.loads(line)
    hd = d.get("header", "").split()
    meta[d["accession"]] = hd[1] if len(hd) > 1 else "NA"
hold = {"Klebsiella", "Staphylococcus", "Enterococcus", "Levilactobacillus",
        "Acinetobacter", "Escherichia", "Borreliella"}
filt = [(a, s) for a, s in seqs if meta.get(a) not in hold]
print("hold-filtered seqs", len(filt))
fam2id = {f: i for i, f in enumerate(T.FAMILIES)}
print("filt windows", len(T.WinDS(filt, sites, fam2id, maxlen=2048, seed=0)))
ctrl = list(seqs)
random.Random(42).shuffle(ctrl)
ctrl = ctrl[:701]
print("ctrl plasmids", len(ctrl), "ctrl windows", len(T.WinDS(ctrl, sites, fam2id, maxlen=2048, seed=0)))
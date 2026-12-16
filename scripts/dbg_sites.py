import json, random, sys
sys.path.insert(0, "/path/to/plasmid_gfm_pilot/scripts")
from train_lora_v3 import load_sites, read_fasta, WinDS, FAMILIES

sites = load_sites("/path/to/plasmid_gfm_pilot/data2/features/features2.json")
seqs = list(read_fasta("/path/to/plasmid_gfm_pilot/data2/plasmids.fasta"))
random.Random(0).shuffle(seqs)
seqs = seqs[:150]
accs = [a.split()[0] for a, _ in seqs]
print("sample acc", accs[:3])
print("site keys", list(sites)[:3])
print("matched", sum(a in sites for a in accs), "of", len(accs))
fam2id = {f: i for i, f in enumerate(FAMILIES)}
ds = WinDS(seqs, sites, fam2id)
print("items", len(ds))
from collections import Counter
print(Counter(k for _, _, k, _ in ds.items))
print(Counter(f for _, _, k, f in ds.items if f >= 0).most_common(5))
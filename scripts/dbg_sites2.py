import sys
sys.path.insert(0, "/path/to/plasmid_gfm_pilot/scripts")
from train_lora_v3 import load_sites, read_fasta

sites = load_sites("/path/to/plasmid_gfm_pilot/data2/features/features2.json")
seqs = dict()
for a, s in read_fasta("/path/to/plasmid_gfm_pilot/data2/plasmids.fasta"):
    seqs[a.split()[0]] = s
common = [a for a in sites if a in seqs]
print("annotated & present", len(common))
for a in common[:5]:
    d = sites[a]
    print(a, len(seqs[a]), "arg", len(d["arg"]), "mob", len(d["mob"]), "cds", len(d["cds"]),
          "arg_in_bounds", sum(1 for s, e, f in d["arg"] if 256 < (s + e) // 2 < len(seqs[a]) - 256))
tot = sum(sum(1 for s, e, f in sites[a]["arg"] if 256 < (s + e) // 2 < len(seqs[a]) - 256) for a in common)
print("usable arg windows", tot)
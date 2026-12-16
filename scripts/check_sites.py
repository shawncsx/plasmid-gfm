import json, sys
sys.path.insert(0, "/path/to/plasmid_gfm_pilot/scripts")
from train_lora_v3 import load_sites, FAMILIES

sites = load_sites("/path/to/plasmid_gfm_pilot/data2/features/features2.json")
n_arg = sum(len(v["arg"]) for v in sites.values())
n_mob = sum(len(v["mob"]) for v in sites.values())
n_cds = sum(len(v["cds"]) for v in sites.values())
print("plasmids", len(sites), "arg", n_arg, "mob", n_mob, "cds", n_cds)
from collections import Counter
c = Counter(f for v in sites.values() for _, _, f in v["arg"])
print(c.most_common())
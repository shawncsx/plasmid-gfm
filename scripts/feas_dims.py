import json
ROOT = "/path/to/plasmid_gfm_pilot"
d = json.load(open(f"{ROOT}/data2/features/features2.json"))
print("features2 records", len(d))
print("sample keys", list(d)[:3])
import collections, os
meta = [json.loads(l) for l in open(f"{ROOT}/data2/meta_plasmids.jsonl")]
print("meta records", len(meta))
keys = {k.replace("ref|", "").strip("|") for k in d}
print("features2 acc in meta", sum(1 for x in meta if x["accession"] in keys))
# count plasmids with >=1 CDS
n_cds = sum(1 for k, v in d.items() if any(it[2] == "CDS" for it in v))
print("features2 with CDS", n_cds)
for f in ("query_plasmids.fasta",):
    p = f"{ROOT}/card/{f}"
    if os.path.exists(p):
        print(p, sum(1 for l in open(p) if l.startswith(">")))
# result counts for sanity
for f in ("lgout500_base_T1.json", "lgout500_base_T2.json", "lgout500_base_T3.json"):
    p = f"{ROOT}/results/{f}"
    if os.path.exists(p):
        x = json.load(open(p)); print(f, "n_genera", x.get("n_genera"), "summary keys", list(x.get("summary", {}))[:2])
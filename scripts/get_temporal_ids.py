import json, urllib.parse, urllib.request, sys, os
BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
start = sys.argv[1] if len(sys.argv) > 1 else "2025/11/30"
end = sys.argv[2] if len(sys.argv) > 2 else "2026/12/16"
out = sys.argv[3] if len(sys.argv) > 3 else "/path/to/plasmid_gfm_pilot/audit/temporal/ids.txt"
term = (f'(plasmid[Title] AND "complete sequence"[Title]) AND '
        f'("{start}"[PDAT] : "{end}"[PDAT]) AND srcdb_refseq[PROP] AND 2000:200000[SLEN]')
params = {"db": "nuccore", "term": term, "retmax": 10000, "retmode": "json"}
url = BASE + "esearch.fcgi?" + urllib.parse.urlencode(params)
print("url len", len(url), flush=True)
req = urllib.request.Request(url, headers={"User-Agent": "plasmid-gfm/1.0"})
with urllib.request.urlopen(req, timeout=60) as r:
    d = json.load(r)
es = d["esearchresult"]; ids = es["idlist"]
print("count", es["count"], "got", len(ids), flush=True)
os.makedirs(os.path.dirname(out), exist_ok=True)
open(out, "w").write("\n".join(ids) + "\n")
print("wrote", out, flush=True)
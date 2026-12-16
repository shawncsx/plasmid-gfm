import urllib.request, urllib.parse, json
BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "revision-check/1.0"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.load(r)
q = urllib.parse.urlencode({"db": "assembly", "id": "12209071", "retmode": "json"})
d = get(BASE + "esummary.fcgi?" + q)
r = d["result"]["12209071"]
for k in ("assemblyaccession","assemblyname","biosample","bioproject","organism","assemblystatus","seqreleasedate","submissiondate"):
    print(k, "=", r.get(k))
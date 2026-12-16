import urllib.request, urllib.parse, json
BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "revision-check/1.0"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.load(r)
q = urllib.parse.urlencode({"db": "nuccore", "term": "NZ_CP092386.1[Accession]", "retmode": "json"})
d = get(BASE + "esearch.fcgi?" + q)
ids = d["esearchresult"]["idlist"]; print("nuccore uid", ids)
if ids:
    q = urllib.parse.urlencode({"dbfrom": "nuccore", "db": "assembly", "id": ids[0], "retmode": "json"})
    l = get(BASE + "elink.fcgi?" + q)
    print(json.dumps(l, indent=1)[:1200])
    # also biosample link
    q = urllib.parse.urlencode({"dbfrom": "nuccore", "db": "biosample", "id": ids[0], "retmode": "json"})
    try:
        l2 = get(BASE + "elink.fcgi?" + q); print("biosample links", str(l2)[:500])
    except Exception as e: print("biosample ERR", e)
    q = urllib.parse.urlencode({"db": "nuccore", "id": ids[0], "retmode": "json"})
    s = get(BASE + "esummary.fcgi?" + q)
    print(str(s)[:1200])
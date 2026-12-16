import urllib.request, urllib.parse, json
def esearch(term, db="nuccore"):
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + urllib.parse.urlencode(
        {"db": db, "term": term, "retmode": "json", "retmax": 3})
    with urllib.request.urlopen(url, timeout=60) as r:
        return json.load(r)
terms = [
    '(plasmid[Title] AND "complete sequence"[Title]) AND srcdb_refseq[PROP] AND ("2025/11/30"[PDAT] : "2026/12/16"[PDAT])',
    '(plasmid[Title] AND "complete sequence"[Title]) AND ("2025/11/30"[EDAT] : "2026/12/16"[EDAT])',
    '(plasmid[Title] AND "complete sequence"[Title]) AND srcdb_refseq[PROP]',
    '(plasmid[Title] AND "complete sequence"[Title]) AND ("2025/11/30"[PDAT] : "2026/12/16"[PDAT]) AND 2000:200000[SLEN]',
]
for term in terms:
    try:
        d = esearch(term)
        print(term, "=>", d["esearchresult"].get("count"), d["esearchresult"].get("idlist"))
    except Exception as e:
        print("ERR", term, e)
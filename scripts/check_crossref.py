import json, urllib.request, urllib.parse
dois = [
 "10.64898/2026.05.21.726868",
 "10.1093/nargab/lqag103",
 "10.1101/2025.06.04.656517",
 "10.1093/gigascience/giaf132",
 "10.1038/s41586-026-10176-5",
 "10.1038/s41592-024-02523-z",
 "10.1093/nar/gkac920",
]
for d in dois:
    url = "https://api.crossref.org/works/" + urllib.parse.quote(d)
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "revision-check/1.0 (mailto:none@example.org)"})
        with urllib.request.urlopen(req, timeout=25) as r:
            m = json.load(r)["message"]
        print(d, "|", m.get("title", [""])[0][:90], "|", m.get("container-title", [""])[0][:40], "|", m.get("issued", {}).get("date-parts"))
    except Exception as e:
        print(d, "ERR", e)
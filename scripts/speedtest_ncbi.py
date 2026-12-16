#!/usr/bin/env python
"""测 NCBI eutils 批量吞吐：取 50 条质粒 fasta，计时。"""
import time, urllib.request, urllib.parse, json

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

def get(url, timeout=120):
    req = urllib.request.Request(url, headers={"User-Agent": "pilot/0.1 (academic)"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read()

t0 = time.time()
q = urllib.parse.quote('plasmid[Title] AND "complete sequence"[Title] AND bacteria[Organism] AND srcdb_refseq[PROP]')
ids = get(f"{BASE}esearch.fcgi?db=nuccore&term={q}&retmax=50&retmode=json")
ids = json.loads(ids)["esearchresult"]["idlist"]
print("ids", len(ids), "%.1fs" % (time.time() - t0))

t0 = time.time()
url = f"{BASE}efetch.fcgi?db=nuccore&id={','.join(ids)}&rettype=fasta&retmode=text"
data = get(url)
dt = time.time() - t0
print("bytes", len(data), "time %.1fs" % dt, "speed %.1f KB/s" % (len(data) / 1024 / dt))
print(data[:200].decode())
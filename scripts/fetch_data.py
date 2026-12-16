#!/usr/bin/env python
"""下载 pilot 数据集：RefSeq 完整细菌质粒 + 跨 GC 梯度的完整细菌染色体。

产物：
  data/plasmids.fasta   质粒全长序列
  data/chromosomes.fasta 染色体全长序列
  data/meta_plasmids.jsonl / meta_chromosomes.jsonl
"""
import json, os, sys, time, urllib.parse, urllib.request

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
OUT = "/path/to/plasmid_gfm_pilot/data"
os.makedirs(OUT, exist_ok=True)


def get(url, tries=4, timeout=180):
    last = None
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "szu-pilot/0.1 (academic use)"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except Exception as e:
            last = e
            time.sleep(2 + 2 * i)
    raise last


def esearch(term, retmax):
    q = urllib.parse.quote(term)
    url = f"{BASE}esearch.fcgi?db=nuccore&term={q}&retmax={retmax}&retmode=json&sort=relevance"
    d = json.loads(get(url))["esearchresult"]
    return d.get("idlist", []), int(d.get("count", 0))


def efetch_fasta(ids):
    url = f"{BASE}efetch.fcgi?db=nuccore&id={','.join(ids)}&rettype=fasta&retmode=text"
    return get(url).decode("utf-8", "ignore")


def parse_fasta(text):
    recs = []
    acc = None
    buf = []
    for line in text.splitlines():
        if line.startswith(">"):
            if acc is not None:
                recs.append((acc, "".join(buf)))
            acc = line[1:]
            buf = []
        elif line.strip():
            buf.append(line.strip())
    if acc is not None:
        recs.append((acc, "".join(buf)))
    return recs


def fetch_plasmids(n_max=1500):
    term = ('plasmid[Title] AND "complete sequence"[Title] AND bacteria[Organism] '
            'AND srcdb_refseq[PROP] AND 2000:60000[SLEN]')
    ids, total = esearch(term, n_max)
    print(f"[plasmid] hit={total} take={len(ids)}", flush=True)
    fp = open(f"{OUT}/plasmids.fasta", "w")
    fm = open(f"{OUT}/meta_plasmids.jsonl", "w")
    seen = set()
    n = 0
    for i in range(0, len(ids), 100):
        chunk = ids[i:i + 100]
        txt = efetch_fasta(chunk)
        recs = parse_fasta(txt)
        for head, seq in recs:
            acc = head.split()[0]
            if acc in seen or len(seq) < 1000:
                continue
            seen.add(acc)
            fp.write(f">{head}\n{seq}\n")
            fm.write(json.dumps({"accession": acc, "header": head, "length": len(seq),
                                 "replicon": "plasmid"}, ensure_ascii=False) + "\n")
            n += 1
        print(f"  batch {i//100}: +{len(recs)} total={n}", flush=True)
        time.sleep(0.4)
    fp.close(); fm.close()
    print(f"[plasmid] done n={n}", flush=True)


def fetch_chromosomes(n_pick=24):
    term = '"complete genome"[Title] AND bacteria[Organism] AND srcdb_refseq[PROP] AND 1200000:8000000[SLEN]'
    ids, total = esearch(term, 400)
    print(f"[chrom] hit={total} take={len(ids)}", flush=True)
    # 用 esummary 拿长度，按长度做确定性抽样，覆盖不同基因组规模
    accs, metas = [], []
    for i in range(0, len(ids), 200):
        chunk = ids[i:i + 200]
        url = f"{BASE}esummary.fcgi?db=nuccore&id={','.join(chunk)}&retmode=json"
        d = json.loads(get(url))["result"]
        for uid in d.get("uids", []):
            r = d[uid]
            accs.append(r["accessionversion"])
            metas.append({"uid": uid, "accession": r["accessionversion"],
                          "length": int(r["slen"]), "title": r.get("title", "")})
    metas.sort(key=lambda x: x["length"])
    step = max(1, len(metas) // n_pick)
    picked = metas[::step][:n_pick]
    print(f"[chrom] picked {len(picked)} genomes, lengths {picked[0]['length']}..{picked[-1]['length']}", flush=True)

    fp = open(f"{OUT}/chromosomes.fasta", "w")
    fm = open(f"{OUT}/meta_chromosomes.jsonl", "w")
    for k, m in enumerate(picked):
        txt = efetch_fasta([m["uid"]])
        recs = parse_fasta(txt)
        if not recs:
            print(f"  skip {m['accession']}", flush=True)
            continue
        head, seq = recs[0]
        fp.write(f">{head}\n{seq}\n")
        fm.write(json.dumps({"accession": m["accession"], "header": head, "length": len(seq),
                             "title": m["title"], "replicon": "chromosome"}, ensure_ascii=False) + "\n")
        print(f"  [{k+1}/{len(picked)}] {m['accession']} {len(seq)/1e6:.2f}Mb", flush=True)
        time.sleep(0.35)
    fp.close(); fm.close()
    print("[chrom] done", flush=True)


if __name__ == "__main__":
    t0 = time.time()
    fetch_plasmids()
    fetch_chromosomes()
    print("elapsed %.1f min" % ((time.time() - t0) / 60), flush=True)
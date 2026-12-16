#!/usr/bin/env python
"""扩容版数据：6000 条质粒 + 120 个完整细菌基因组（跨 GC 与长度分层）。"""
import json, os, time, urllib.parse, urllib.request

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
OUT = "/path/to/plasmid_gfm_pilot/data2"
os.makedirs(OUT, exist_ok=True)


def get(url, tries=4, timeout=240):
    last = None
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "szu-pilot/0.2 (academic use)"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except Exception as e:
            last = e
            time.sleep(3 + 3 * i)
    raise last


def esearch(term, retmax):
    q = urllib.parse.quote(term)
    d = json.loads(get(f"{BASE}esearch.fcgi?db=nuccore&term={q}&retmax={retmax}&retmode=json&sort=relevance"))["esearchresult"]
    return d.get("idlist", []), int(d.get("count", 0))


def efetch_fasta(ids):
    return get(f"{BASE}efetch.fcgi?db=nuccore&id={','.join(ids)}&rettype=fasta&retmode=text").decode("utf-8", "ignore")


def parse_fasta(text):
    recs, acc, buf = [], None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if acc is not None:
                recs.append((acc, "".join(buf)))
            acc, buf = line[1:], []
        elif line.strip():
            buf.append(line.strip())
    if acc is not None:
        recs.append((acc, "".join(buf)))
    return recs


def main():
    # 质粒
    term = ('plasmid[Title] AND "complete sequence"[Title] AND bacteria[Organism] '
            'AND srcdb_refseq[PROP] AND 2000:60000[SLEN]')
    ids, total = esearch(term, 6000)
    print(f"[plasmid] hit={total} take={len(ids)}", flush=True)
    fp = open(f"{OUT}/plasmids.fasta", "w"); fm = open(f"{OUT}/meta_plasmids.jsonl", "w")
    seen, n = set(), 0
    for i in range(0, len(ids), 150):
        chunk = ids[i:i + 150]
        try:
            recs = parse_fasta(efetch_fasta(chunk))
        except Exception as e:
            print("  fail chunk", i, e, flush=True); continue
        for head, seq in recs:
            acc = head.split()[0]
            if acc in seen or len(seq) < 1000:
                continue
            seen.add(acc); n += 1
            fp.write(f">{head}\n{seq}\n")
            fm.write(json.dumps({"accession": acc, "header": head, "length": len(seq)}, ensure_ascii=False) + "\n")
        print(f"  batch {i//150}: total={n}", flush=True)
        time.sleep(0.3)
    fp.close(); fm.close()
    print(f"[plasmid] done {n}", flush=True)

    # 染色体
    term = '"complete genome"[Title] AND bacteria[Organism] AND srcdb_refseq[PROP] AND 1200000:8000000[SLEN]'
    ids, total = esearch(term, 600)
    print(f"[chrom] hit={total}", flush=True)
    metas = []
    for i in range(0, len(ids), 200):
        d = json.loads(get(f"{BASE}esummary.fcgi?db=nuccore&id={','.join(ids[i:i+200])}&retmode=json"))["result"]
        for uid in d.get("uids", []):
            r = d[uid]
            metas.append({"uid": uid, "accession": r["accessionversion"], "length": int(r["slen"]), "title": r.get("title", "")})
    metas.sort(key=lambda x: x["length"])
    step = max(1, len(metas) // 120)
    picked = metas[::step][:120]
    print(f"[chrom] picked {len(picked)}", flush=True)
    fp = open(f"{OUT}/chromosomes.fasta", "w"); fm = open(f"{OUT}/meta_chromosomes.jsonl", "w")
    for k, m in enumerate(picked):
        try:
            recs = parse_fasta(efetch_fasta([m["uid"]]))
        except Exception as e:
            print("  fail", m["accession"], e, flush=True); continue
        if not recs:
            continue
        head, seq = recs[0]
        fp.write(f">{head}\n{seq}\n")
        fm.write(json.dumps({"accession": m["accession"], "length": len(seq), "title": m["title"]}, ensure_ascii=False) + "\n")
        if (k + 1) % 10 == 0:
            print(f"  [{k+1}/{len(picked)}] {m['accession']} {len(seq)/1e6:.2f}Mb", flush=True)
        time.sleep(0.2)
    fp.close(); fm.close()
    print("[chrom] done", flush=True)


if __name__ == "__main__":
    t0 = time.time()
    main()
    print("elapsed %.1f min" % ((time.time() - t0) / 60), flush=True)
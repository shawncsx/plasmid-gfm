#!/usr/bin/env python
"""抓质粒的 feature table，取 CDS / 转座酶边界坐标。"""
import json, os, random, time, urllib.request

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
ROOT = "/path/to/plasmid_gfm_pilot"
OUT = f"{ROOT}/data2/features"
os.makedirs(OUT, exist_ok=True)
N_PLASMID = 400


def get(url, tries=4, timeout=180):
    last = None
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "szu-pilot/0.3 (academic use)"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except Exception as e:
            last = e; time.sleep(3 + 3 * i)
    raise last


def parse_ft(text):
    """返回 {accession: [(start, end, key, product), ...]}"""
    recs, acc, feats = {}, None, []
    cur = None
    for line in text.splitlines():
        if line.startswith(">Feature"):
            if acc:
                recs[acc] = feats
            acc = line.split()[1]
            feats, cur = [], None
            continue
        cols = line.split("\t")
        if len(cols) >= 3 and cols[1].strip() and not cols[0].strip().startswith(" "):
            try:
                s, e = int(cols[0]), int(cols[1])
            except ValueError:
                cur = None
                continue
            cur = [s, e, cols[2], ""]
            feats.append(cur)
        elif cur is not None and len(cols) >= 3 and cols[2].startswith("product"):
            cur[3] = cols[3] if len(cols) > 3 else ""
    if acc:
        recs[acc] = feats
    return recs


def main():
    accs = []
    with open(f"{ROOT}/data2/meta_plasmids.jsonl") as f:
        for line in f:
            d = json.loads(line)
            if 8000 <= d["length"] <= 40000:
                accs.append(d["accession"])
    random.Random(0).shuffle(accs)
    accs = accs[:N_PLASMID]
    print("plasmid with feature table:", len(accs), flush=True)
    out = {}
    for i in range(0, len(accs), 20):
        chunk = accs[i:i + 20]
        txt = get(f"{BASE}efetch.fcgi?db=nuccore&id={','.join(chunk)}&rettype=ft&retmode=text").decode("utf-8", "ignore")
        rec = parse_ft(txt)
        for k, v in rec.items():
            out[k] = v
        print(f"  {i+len(chunk)}/{len(accs)} got={len(out)}", flush=True)
        time.sleep(0.3)
    json.dump(out, open(f"{OUT}/features.json", "w"))
    n_genes = sum(len(v) for v in out.values())
    print("records", len(out), "features", n_genes)


if __name__ == "__main__":
    main()
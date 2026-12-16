#!/usr/bin/env python
"""扩容注释：抓 1500 条质粒的 feature table（只取有完整注释的）。"""
import json, os, random, time, urllib.request

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
ROOT = "/path/to/plasmid_gfm_pilot"
OUT = f"{ROOT}/data2/features"
os.makedirs(OUT, exist_ok=True)
N_PLASMID = 1500


def get(url, tries=4, timeout=180):
    last = None
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "szu-pilot/0.4 (academic use)"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except Exception as e:
            last = e; time.sleep(2 + 2 * i)
    raise last


def parse_ft(text):
    recs, acc, feats, cur = {}, None, [], None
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
        elif cur is not None and len(cols) >= 5 and cols[3] == "product":
            cur[3] = cols[4].strip()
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
    random.Random(1).shuffle(accs)
    accs = accs[:N_PLASMID]
    print("target", len(accs), flush=True)
    out = {}
    for i in range(0, len(accs), 25):
        chunk = accs[i:i + 25]
        txt = get(f"{BASE}efetch.fcgi?db=nuccore&id={','.join(chunk)}&rettype=ft&retmode=text").decode("utf-8", "ignore")
        out.update(parse_ft(txt))
        if (i // 25) % 4 == 0:
            print(f"  {i+len(chunk)}/{len(accs)} got={len(out)}", flush=True)
        time.sleep(0.2)
    json.dump(out, open(f"{OUT}/features2.json", "w"))
    print("records", len(out), "features", sum(len(v) for v in out.values()))


if __name__ == "__main__":
    main()
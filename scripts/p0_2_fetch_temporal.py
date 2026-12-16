#!/usr/bin/env python
"""P0-2 step 1: fetch RefSeq complete plasmids released after 2025-11-29.

Query
  (plasmid[Title] AND "complete sequence"[Title]) AND (PDAT range)
  AND srcdb_refseq[PROP] AND 2000:200000[SLEN]
  (2025-11-29 is the PMDB access date reported for the Genos-m corpus; the
   window starts the next day, 2025/11/30.)

Outputs (in --outdir)
  plasmids.fasta
  meta_plasmids.jsonl   (accession, header, length)
  features.json         (raw feature-table parser output, same parser as features2.json)
  fetch_stats.json
"""
import argparse
import json
import os
import time
import urllib.parse
import urllib.request

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
ROOT = "/path/to/plasmid_gfm_pilot"


def get_text(endpoint, params, tries=5, timeout=180):
    params = dict(params)
    key = os.environ.get("NCBI_API_KEY")
    if key:
        params["api_key"] = key
    url = BASE + endpoint + "?" + urllib.parse.urlencode(params)
    last = None
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "plasmid-gfm-p0-2/1.0"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except Exception as e:
            last = e
            time.sleep(2 + 2 * i)
    raise last


def get_json(endpoint, params, **kw):
    return json.loads(get_text(endpoint, params, **kw))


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


def chunks(xs, n):
    for i in range(0, len(xs), n):
        yield xs[i:i + n]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--start", default="2025/11/30")
    ap.add_argument("--end", default="2026/12/16")
    ap.add_argument("--outdir", default=f"{ROOT}/audit/temporal")
    ap.add_argument("--sleep", type=float, default=0.38)
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    term = (f'(plasmid[Title] AND "complete sequence"[Title]) AND '
            f'("{args.start}"[PDAT] : "{args.end}"[PDAT]) AND '
            f'srcdb_refseq[PROP] AND 2000:200000[SLEN]')
    print("term:", term, flush=True)
    d = get_json("esearch.fcgi", {"db": "nuccore", "term": term, "retmax": 0,
                                  "retmode": "json", "usehistory": "y"})
    es = d["esearchresult"]
    count = int(es["count"])
    print("eligible RefSeq records:", count, flush=True)
    stats = {"term": term, "count": count, "fasta_records": 0,
             "feature_records": 0, "notes": "Eligibility of genera is computed later by p0_2_build_temporal_tasks.py"}

    ids = []
    for retstart in range(0, count, 5000):
        d = get_json("esearch.fcgi", {"db": "nuccore", "term": term, "retmax": 5000,
                                      "retstart": retstart, "retmode": "json"})
        ids += d.get("esearchresult", {}).get("idlist", [])
        print("  listed", len(ids), "/", count, flush=True)
        time.sleep(args.sleep)

    # fetch fasta + metadata in batches
    fa_path = os.path.join(args.outdir, "plasmids.fasta")
    meta_path = os.path.join(args.outdir, "meta_plasmids.jsonl")
    feats_path = os.path.join(args.outdir, "features.json")
    have = set()
    if os.path.exists(meta_path) and os.path.exists(fa_path):
        for line in open(meta_path):
            try:
                have.add(json.loads(line)["accession"])
            except Exception:
                pass
    print("existing fasta records:", len(have), flush=True)
    fa = open(fa_path, "a")
    meta = open(meta_path, "a")
    for bi, chunk in enumerate(chunks(ids, 100)):
        txt = get_text("efetch.fcgi", {"db": "nuccore", "id": ",".join(chunk),
                                       "rettype": "fasta", "retmode": "text"}).decode("utf-8", "ignore")
        cur_head, buf = None, []
        def flush():
            nonlocal cur_head, buf
            if cur_head is None:
                return
            acc = cur_head.split()[0]
            seq = "".join(buf).upper()
            if acc not in have and seq:
                fa.write(">" + cur_head + "\n" + seq + "\n")
                meta.write(json.dumps({"accession": acc, "header": cur_head, "length": len(seq)}) + "\n")
                have.add(acc)
                stats["fasta_records"] += 1
            cur_head, buf = None, []
        for line in txt.splitlines():
            if line.startswith(">"):
                flush()
                cur_head, buf = line[1:].strip(), []
            else:
                buf.append(line.strip())
        flush()
        if bi % 10 == 0:
            print("  fasta", len(have), "/", count, flush=True)
        time.sleep(args.sleep)
    fa.close()
    meta.close()

    # fetch feature tables (25 per request), resumable
    feats = {}
    if os.path.exists(feats_path):
        try:
            feats = json.load(open(feats_path))
        except Exception:
            feats = {}
    have_feat = {k.replace("ref|", "").strip("|") for k in feats}
    todo = [i for i in ids if i not in ids]  # ids are UIDs, feature keys are accessions; fetch all
    done_batches = 0
    for ci, chunk in enumerate(chunks(ids, 25)):
        txt = get_text("efetch.fcgi", {"db": "nuccore", "id": ",".join(chunk),
                                       "rettype": "ft", "retmode": "text"}).decode("utf-8", "ignore")
        got = parse_ft(txt)
        new = 0
        for k, v in got.items():
            kk = k.replace("ref|", "").strip("|")
            if kk not in have_feat and kk not in feats:
                feats[k] = v
                have_feat.add(kk)
                new += 1
                stats["feature_records"] += 1
        done_batches += 1
        if done_batches % 10 == 0:
            print("  features", len(feats), "/", count, flush=True)
            json.dump(feats, open(feats_path, "w"))
        time.sleep(args.sleep)
    json.dump(feats, open(feats_path, "w"))
    stats["n_ids"] = len(ids)
    stats["n_features_total"] = len(feats)
    json.dump(stats, open(os.path.join(args.outdir, "fetch_stats.json"), "w"), indent=1)
    print(json.dumps(stats, indent=1), flush=True)


if __name__ == "__main__":
    main()
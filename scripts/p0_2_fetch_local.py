"""P0-2 step 1 (local parallel version): fetch RefSeq complete plasmids
released 2025-11-30 .. 2026-12-16, plus feature tables. Same outputs as
p0_2_fetch_temporal.py. Uses concurrent NCBI efetch batches because the lab
server route to NCBI is ~17 KB/s per connection.
"""
import argparse, json, os, subprocess, time, urllib.parse
from concurrent.futures import ThreadPoolExecutor

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

def get_text(endpoint, params, tries=6, timeout=180):
    params = dict(params)
    key = os.environ.get("NCBI_API_KEY")
    if key: params["api_key"] = key
    url = BASE + endpoint + "?" + urllib.parse.urlencode(params)
    last = None
    for i in range(tries):
        try:
            p = subprocess.run(["curl", "-sS", "--max-time", str(timeout), "-A", "plasmid-gfm-p0-2-local/1.0", url],
                               capture_output=True, timeout=timeout + 10)
            if p.returncode != 0:
                raise RuntimeError(p.stderr.decode("utf-8", "ignore")[:200])
            return p.stdout
        except Exception as e:
            last = e; time.sleep(2 + 2 * i)
    raise last

def get_json(endpoint, params, **kw):
    return json.loads(get_text(endpoint, params, **kw))

def parse_ft(text):
    recs, acc, feats, cur = {}, None, [], None
    for line in text.splitlines():
        if line.startswith(">Feature"):
            if acc: recs[acc] = feats
            acc = line.split()[1]; feats, cur = [], None; continue
        cols = line.split("\t")
        if len(cols) >= 3 and cols[1].strip() and not cols[0].strip().startswith(" "):
            try: s, e = int(cols[0]), int(cols[1])
            except ValueError: cur = None; continue
            cur = [s, e, cols[2], ""]; feats.append(cur)
        elif cur is not None and len(cols) >= 5 and cols[3] == "product":
            cur[3] = cols[4].strip()
    if acc: recs[acc] = feats
    return recs

def parse_fasta(txt):
    out = []; head = None; buf = []
    for line in txt.splitlines():
        if line.startswith(">"):
            if head is not None: out.append((head, "".join(buf).upper()))
            head = line[1:].strip(); buf = []
        else:
            buf.append(line.strip())
    if head is not None: out.append((head, "".join(buf).upper()))
    return out

def fetch_fasta(chunk):
    txt = get_text("efetch.fcgi", {"db": "nuccore", "id": ",".join(chunk), "rettype": "fasta", "retmode": "text"}).decode("utf-8", "ignore")
    return parse_fasta(txt)

def fetch_ft(chunk):
    txt = get_text("efetch.fcgi", {"db": "nuccore", "id": ",".join(chunk), "rettype": "ft", "retmode": "text"}).decode("utf-8", "ignore")
    return parse_ft(txt)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--start", default="2025/11/30"); ap.add_argument("--end", default="2026/12/16")
    ap.add_argument("--outdir", required=True); ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--sleep", type=float, default=0.1)
    ap.add_argument("--ids-file", default="")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    term = (f'(plasmid[Title] AND "complete sequence"[Title]) AND '
            f'("{a.start}"[PDAT] : "{a.end}"[PDAT]) AND srcdb_refseq[PROP] AND 2000:200000[SLEN]')
    if a.ids_file and os.path.exists(a.ids_file):
        ids = [x.strip() for x in open(a.ids_file) if x.strip()]
        count = len(ids); print("using ids-file", a.ids_file, len(ids), flush=True)
    else:
        d = get_json("esearch.fcgi", {"db": "nuccore", "term": term, "retmax": 0, "retmode": "json", "usehistory": "y"})
        count = int(d["esearchresult"]["count"]); print("term:", term, flush=True); print("eligible RefSeq records:", count, flush=True)
        ids = []
        for retstart in range(0, count, 500):
            d = get_json("esearch.fcgi", {"db": "nuccore", "term": term, "retmax": 500, "retstart": retstart, "retmode": "json"})
            got = d.get("esearchresult", {}).get("idlist", [])
            ids += got
            print("  listed", len(ids), "/", count, flush=True); time.sleep(0.2)
            if not got:
                break
    stat = {"term": term, "count": count, "n_ids": len(ids), "fasta_records": 0, "feature_records": 0}
    # fasta batches of 50, concurrent with output in order
    fa_path = os.path.join(a.outdir, "plasmids.fasta"); meta_path = os.path.join(a.outdir, "meta_plasmids.jsonl")
    fa = open(fa_path, "w"); meta = open(meta_path, "w")
    batches = [ids[i:i+50] for i in range(0, len(ids), 50)]
    t0 = time.time(); done = 0; have = set()
    with ThreadPoolExecutor(max_workers=a.workers) as ex:
        for res in ex.map(fetch_fasta, batches):
            done += 1
            if done % 10 == 0:
                print(f"  fasta batch {done}/{len(batches)} records {stat['fasta_records']} {time.time()-t0:.0f}s", flush=True)
            for head, seq in res:
                acc = head.split()[0]
                if acc in have or not seq: continue
                fa.write(">" + head + "\n" + seq + "\n"); meta.write(json.dumps({"accession": acc, "header": head, "length": len(seq)}) + "\n")
                have.add(acc); stat["fasta_records"] += 1
            if done % 10 == 0:
                fa.flush(); meta.flush()
            time.sleep(a.sleep)
    fa.close(); meta.close()
    print("fasta done", stat["fasta_records"], "%.0fs" % (time.time()-t0), flush=True)
    # feature tables batches of 25, concurrent
    fbatches = [ids[i:i+25] for i in range(0, len(ids), 25)]
    feats = {}; done = 0; t1 = time.time()
    with ThreadPoolExecutor(max_workers=a.workers) as ex:
        for res in ex.map(fetch_ft, fbatches):
            done += 1
            for k, v in res.items():
                kk = k.replace("ref|", "").strip("|")
                if k not in feats and all(kk != x.replace("ref|", "").strip("|") for x in ()):
                    feats[k] = v
            if done % 10 == 0:
                print(f"  features batch {done}/{len(fbatches)} records {len(feats)} {time.time()-t1:.0f}s", flush=True)
            time.sleep(a.sleep)
    stat["feature_records"] = len(feats)
    json.dump(feats, open(os.path.join(a.outdir, "features.json"), "w"))
    stat["elapsed_fasta_s"] = round(time.time()-t0, 1); stat["elapsed_features_s"] = round(time.time()-t1, 1)
    json.dump(stat, open(os.path.join(a.outdir, "fetch_stats.json"), "w"), indent=1)
    print(json.dumps(stat, indent=1), flush=True)

if __name__ == "__main__":
    main()
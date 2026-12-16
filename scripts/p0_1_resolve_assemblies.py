#!/usr/bin/env python
"""P0-1 fix: resolve NCBI assembly metadata per nuccore UID correctly.

The original p0_1_meta_map.py sent comma-separated ids to ELink; ELink groups
all source ids into one linkset, so only one assembly per batch was assigned
(erroneous). This script re-queries ELink using repeated id= parameters, which
returns one linkset per source UID (verified), then fetches assembly esummary.
It updates results/p0_1_meta_map.tsv in place with resolved assembly fields.
"""
import concurrent.futures as cf
import csv
import json
import os
import subprocess
import time
import urllib.parse

ROOT = "/path/to/plasmid_gfm_pilot"
BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
COLS = ["plasmid_acc", "host_genus", "nuccore_uid", "title", "length", "createdate",
        "assembly_uid", "assembly_accession", "biosample", "bioproject", "organism",
        "assembly_status", "release_date", "ftp_path"]


def curl_json(url, timeout=90, tries=4):
    last = None
    for i in range(tries):
        try:
            p = subprocess.run(["curl", "-sS", "--max-time", str(timeout), "-A", "plasmid-gfm-audit/1.0", url],
                               capture_output=True, timeout=timeout + 10)
            if p.returncode != 0:
                raise RuntimeError(p.stderr.decode("utf-8", "ignore")[:200])
            return json.loads(p.stdout)
        except Exception as e:
            last = e
            time.sleep(1.5 * (i + 1))
    raise last


def chunks(xs, n):
    for i in range(0, len(xs), n):
        yield xs[i:i + n]


def elink_batch(uids):
    # repeated id= preserves per-record linksets (comma-separated collapses them)
    q = "&".join("id=" + u for u in uids)
    url = BASE + "elink.fcgi?dbfrom=nuccore&db=assembly&retmode=json&" + q
    d = curl_json(url)
    out = {}
    for ls in d.get("linksets", []):
        ids = ls.get("ids", [])
        if not ids:
            continue
        src = str(ids[0])
        tgt = []
        for ldb in ls.get("linksetdbs", []):
            if ldb.get("dbto") == "assembly":
                tgt += [str(x) for x in ldb.get("links", [])]
        if tgt:
            out[src] = tgt[0]
    return out


def esummary_assembly(auids):
    url = BASE + "esummary.fcgi?db=assembly&retmode=json&id=" + ",".join(auids)
    d = curl_json(url)
    res = d.get("result", {})
    out = {}
    for uid in res.get("uids", []):
        r = res.get(uid, {})
        out[str(uid)] = {
            "assembly_accession": r.get("assemblyaccession", "") or "",
            "biosample": r.get("biosample", "") or "",
            "bioproject": r.get("bioproject", "") or "",
            "organism": (r.get("organism") or "").replace("\t", " "),
            "assembly_status": r.get("assemblystatus", "") or "",
            "release_date": (r.get("seqreleasedate") or r.get("submissiondate") or "").replace("\t", " "),
            "ftp_path": r.get("ftppath_refseq") or r.get("ftppath_genbank") or "",
        }
    return out


def main():
    path = f"{ROOT}/results/p0_1_meta_map.tsv"
    with open(path) as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    uids = sorted({r["nuccore_uid"] for r in rows if r.get("nuccore_uid") not in ("", "NA")})
    print("nuccore uids", len(uids), flush=True)
    uid2asm = {}
    batches = list(chunks(uids, 40))
    for i, b in enumerate(batches):
        try:
            got = elink_batch(b)
            uid2asm.update(got)
        except Exception as e:
            print("elink batch error", i, e, flush=True)
        if i % 5 == 0:
            print("elink", i + 1, "/", len(batches), "mapped", len(uid2asm), flush=True)
        time.sleep(0.15)
    print("uids with assembly", len(uid2asm), "/", len(uids), flush=True)
    auids = sorted(set(uid2asm.values()))
    asm = {}
    abatches = list(chunks(auids, 150))
    for i, b in enumerate(abatches):
        for attempt in range(4):
            try:
                asm.update(esummary_assembly(b))
                break
            except Exception as e:
                print("esummary batch retry", i, e, flush=True)
                time.sleep(2 + attempt * 2)
        if i % 2 == 0:
            print("assembly", i + 1, "/", len(abatches), "resolved", len(asm), flush=True)
        time.sleep(0.15)
    n_asm = 0
    for r in rows:
        uid = r.get("nuccore_uid", "")
        au = uid2asm.get(uid, "")
        ai = asm.get(au, {})
        r["assembly_uid"] = au or "NA"
        for k in ("assembly_accession", "biosample", "bioproject", "organism",
                  "assembly_status", "release_date", "ftp_path"):
            r[k] = ai.get(k, "") or "NA"
        if r["assembly_accession"] not in ("", "NA"):
            n_asm += 1
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLS, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print("updated", path, "rows", len(rows), "with_assembly", n_asm, flush=True)
    json.dump({"n_plasmids": len(rows), "n_nuccore_resolved": len(uids),
               "n_with_assembly_uid": len(uid2asm), "n_with_assembly_accession": n_asm},
              open(f"{ROOT}/results/p0_1_meta_map_summary.json", "w"), indent=1)


if __name__ == "__main__":
    main()
#!/usr/bin/env python
"""P0-1 step 1: map each annotated plasmid accession to its NCBI source assembly.

Input : data2/features/features2.json (keys are the annotated plasmids) or a
        newline-delimited accession list.
Output: TSV with nuccore metadata and linked assembly metadata (assembly
        accession, biosample, bioproject, organism, ftp path, release date).

Resumable: existing output rows are skipped. E-utilities are polled at <=3/s;
set NCBI_API_KEY to raise the limit.
"""
import argparse
import json
import os
import re
import subprocess
import time
import urllib.parse

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
ROOT = "/path/to/plasmid_gfm_pilot"
COLS = ["plasmid_acc", "host_genus", "nuccore_uid", "title", "length", "createdate",
        "assembly_uid", "assembly_accession", "biosample", "bioproject", "organism",
        "assembly_status", "release_date", "ftp_path"]


def norm_acc(a):
    return a.replace("ref|", "").strip("|").split(".")[0] if False else a.replace("ref|", "").strip("|")


def get_json(endpoint, params, tries=5, timeout=90):
    params = dict(params)
    key = os.environ.get("NCBI_API_KEY")
    if key:
        params["api_key"] = key
    url = BASE + endpoint + "?" + urllib.parse.urlencode(params)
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


def load_targets(args):
    if args.accessions:
        accs = [x.strip() for x in open(args.accessions) if x.strip()]
    else:
        raw = json.load(open(args.features))
        accs = [k.replace("ref|", "").strip("|") for k in raw.keys()]
    # keep header-order-independent, remove duplicates
    seen, out = set(), []
    for a in accs:
        a = a.split()[0]
        if a not in seen:
            seen.add(a)
            out.append(a)
    return out


def genus_map(meta_jsonl):
    gm = {}
    for line in open(meta_jsonl):
        d = json.loads(line)
        hd = d.get("header", "").split()
        gm[d["accession"]] = hd[1] if len(hd) > 1 else "NA"
    return gm


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--features", default=f"{ROOT}/data2/features/features2.json")
    ap.add_argument("--accessions", default="")
    ap.add_argument("--meta-jsonl", default=f"{ROOT}/data2/meta_plasmids.jsonl")
    ap.add_argument("--out", default=f"{ROOT}/results/p0_1_meta_map.tsv")
    ap.add_argument("--sleep", type=float, default=0.38)
    args = ap.parse_args()
    os.makedirs(os.path.dirname(args.out), exist_ok=True)

    targets = load_targets(args)
    gm = genus_map(args.meta_jsonl) if os.path.exists(args.meta_jsonl) else {}
    print("target plasmids", len(targets), flush=True)

    done = set()
    if os.path.exists(args.out) and os.path.getsize(args.out) > 0:
        with open(args.out) as f:
            hdr = f.readline().rstrip("\n").split("\t")
            for line in f:
                c = line.rstrip("\n").split("\t")
                if c and c[0]:
                    done.add(c[0])
        write_header = False
    else:
        write_header = True

    out = open(args.out, "a")
    if write_header:
        out.write("\t".join(COLS) + "\n")
        out.flush()

    todo = [a for a in targets if a not in done]
    print("already done", len(done), "todo", len(todo), flush=True)

    # esearch + esummary nuccore -> accession/uid/title/createdate
    acc_info = {}
    for chunk in chunks(todo, 100):
        term = " OR ".join(f"{a}[Accession]" for a in chunk)
        d = get_json("esearch.fcgi", {"db": "nuccore", "term": term, "retmax": 500, "retmode": "json"})
        ids = d.get("esearchresult", {}).get("idlist", [])
        time.sleep(args.sleep)
        if not ids:
            continue
        s = get_json("esummary.fcgi", {"db": "nuccore", "id": ",".join(ids), "retmode": "json"})
        res = s.get("result", {})
        for uid in res.get("uids", []):
            r = res.get(uid, {})
            acc = r.get("accessionversion") or r.get("caption") or ""
            if not acc:
                continue
            acc_info[acc] = {
                "nuccore_uid": uid,
                "title": (r.get("title") or "").replace("\t", " "),
                "length": r.get("slen", ""),
                "createdate": r.get("createdate", ""),
                "assemblyacc": r.get("assemblyacc", ""),
            }
        time.sleep(args.sleep)
        print("  nuccore resolved", len(acc_info), "/", len(todo), flush=True)

    # map requested accessions -> uid (tolerate version mismatch)
    acc2uid = {a: acc_info[a]["nuccore_uid"] for a in acc_info}
    base2acc = {}
    for a in acc_info:
        base2acc.setdefault(re.sub(r"\.\d+$", "", a), a)

    resolved = []
    for a in todo:
        if a in acc2uid:
            resolved.append((a, acc2uid[a]))
        else:
            b = base2acc.get(re.sub(r"\.\d+$", "", a))
            if b:
                resolved.append((a, acc2uid[b]))

    # nuccore -> assembly elink
    uid2asm = {}
    uids = sorted({u for _, u in resolved})
    for chunk in chunks(uids, 150):
        try:
            d = get_json("elink.fcgi", {"dbfrom": "nuccore", "db": "assembly", "id": ",".join(chunk),
                                        "retmode": "json"})
        except Exception as e:
            print("  elink error", e, flush=True)
            time.sleep(2)
            continue
        for ls in d.get("linksets", []):
            src = ls.get("ids", [None])[0]
            if src is None:
                continue
            target = []
            for ldb in ls.get("linksetdbs", []):
                if ldb.get("dbto") == "assembly":
                    target += ldb.get("links", [])
            if target:
                uid2asm[src] = target[0]
        time.sleep(args.sleep)

    # esummary assembly
    asm_info = {}
    auids = sorted(set(uid2asm.values()))
    for chunk in chunks(auids, 150):
        s = get_json("esummary.fcgi", {"db": "assembly", "id": ",".join(chunk), "retmode": "json"})
        res = s.get("result", {})
        for uid in res.get("uids", []):
            r = res.get(uid, {})
            asm_info[uid] = {
                "assembly_accession": r.get("assemblyaccession", ""),
                "biosample": r.get("biosample", "") or "",
                "bioproject": r.get("bioproject", "") or "",
                "organism": (r.get("organism") or "").replace("\t", " "),
                "assembly_status": r.get("assemblystatus", ""),
                "release_date": (r.get("seqreleasedate") or r.get("submissiondate") or "").replace("\t", " "),
                "ftp_path": r.get("ftppath_refseq") or r.get("ftppath_genbank") or "",
            }
        time.sleep(args.sleep)
        print("  assembly resolved", len(asm_info), "/", len(auids), flush=True)

    # write in requested-target order (rows without NCBI hit still recorded)
    info_by_uid = {}
    for acc, d in acc_info.items():
        info_by_uid[d["nuccore_uid"]] = (acc, d)
    for req in todo:
        b = base2acc.get(re.sub(r"\.\d+$", "", req))
        a = req if req in acc_info else b
        if a is None:
            row = {c: "" for c in COLS}
            row["plasmid_acc"] = req
            row["host_genus"] = gm.get(req, "NA")
            for c in ("nuccore_uid", "assembly_uid", "assembly_accession", "biosample",
                      "bioproject", "organism", "assembly_status", "release_date", "ftp_path"):
                row[c] = "NA"
            out.write("\t".join(str(row[c]) for c in COLS) + "\n")
            continue
        d = acc_info[a]
        uid = d["nuccore_uid"]
        au = uid2asm.get(uid, "")
        ai = asm_info.get(au, {})
        row = {
            "plasmid_acc": req,
            "host_genus": gm.get(req, "NA"),
            "nuccore_uid": uid,
            "title": d["title"],
            "length": d["length"],
            "createdate": d["createdate"],
            "assembly_uid": au or "NA",
            "assembly_accession": ai.get("assembly_accession", "NA") or "NA",
            "biosample": ai.get("biosample", "NA") or "NA",
            "bioproject": ai.get("bioproject", "NA") or "NA",
            "organism": ai.get("organism", "NA") or "NA",
            "assembly_status": ai.get("assembly_status", "NA") or "NA",
            "release_date": ai.get("release_date", "NA") or "NA",
            "ftp_path": ai.get("ftp_path", "NA") or "NA",
        }
        out.write("\t".join(str(row[c]) for c in COLS) + "\n")
    out.flush()
    out.close()
    print("wrote", args.out, "targets", len(targets), "nuccore", len(acc_info),
          "assembly", len(asm_info), flush=True)


if __name__ == "__main__":
    main()
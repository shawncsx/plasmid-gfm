#!/usr/bin/env python
"""P0-1 step 3 (sequence-level, bounded): Mash containment screen of the 1,455
annotated plasmids against GTDB R220 representative genomes that matched by
assembly accession in p0_1_gtdb_join.tsv.

This is a bounded audit of the GTDB R220 component only. A negative result means
"no detectable k-mer containment in the screened genomes", not "provably unseen".

Outputs
  results/p0_1_mash_screen.tsv
  results/p0_1_mash_summary.json
  audit/mash/genomes/<assembly_accession>.fna.gz
  audit/mash/sketches/*.msh
"""
import argparse
import json
import os
import re
import subprocess
import time
import urllib.request
import zipfile
from collections import defaultdict

ROOT = "/path/to/plasmid_gfm_pilot"
MASH = "/path/to/home/phylo_preanalysis/env/bin/mash"


def download(url, path, tries=4, timeout=300):
    last = None
    for i in range(tries):
        try:
            p = subprocess.run(["curl", "-sS", "-L", "--max-time", str(timeout), "-A", "plasmid-gfm-audit/1.0",
                                "-o", path + ".part", url], capture_output=True, timeout=timeout + 10)
            if p.returncode != 0 or not os.path.exists(path + ".part") or os.path.getsize(path + ".part") == 0:
                raise RuntimeError(p.stderr.decode("utf-8", "ignore")[:200])
            os.replace(path + ".part", path)
            return True
        except Exception as e:
            last = e
            time.sleep(2 * (i + 1))
    print("  download failed", url, last, flush=True)
    return False


def write_query_fasta(features_json, plasmids_fasta, out):
    raw = json.load(open(features_json))
    keep = {k.replace("ref|", "").strip("|") for k in raw}
    n = 0
    with open(out, "w") as o:
        name, buf = None, []
        def flush():
            nonlocal n
            if name is not None and name.split()[0] in keep:
                o.write(">" + name.split()[0] + "\n" + "".join(buf).upper() + "\n")
                n += 1
        for line in open(plasmids_fasta):
            if line.startswith(">"):
                flush()
                name, buf = line[1:].strip(), []
            else:
                buf.append(line.strip())
        flush()
    return n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--join", default=f"{ROOT}/results/p0_1_gtdb_join.tsv")
    ap.add_argument("--features", default=f"{ROOT}/data2/features/features2.json")
    ap.add_argument("--plasmids", default=f"{ROOT}/data2/plasmids.fasta")
    ap.add_argument("--outdir", default=f"{ROOT}/audit/mash")
    ap.add_argument("--screen", default=f"{ROOT}/results/p0_1_mash_screen.tsv")
    ap.add_argument("--summary", default=f"{ROOT}/results/p0_1_mash_summary.json")
    ap.add_argument("--mash", default=MASH)
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    gdir = os.path.join(args.outdir, "genomes")
    sdir = os.path.join(args.outdir, "sketches")
    os.makedirs(gdir, exist_ok=True)
    os.makedirs(sdir, exist_ok=True)

    accs = set()
    if os.path.exists(args.join):
        with open(args.join) as f:
            hdr = f.readline().rstrip("\n").split("\t")
            ix = {k: i for i, k in enumerate(hdr)}
            for line in f:
                c = line.rstrip("\n").split("\t")
                if c[ix["gtdb_match"]] != "none":
                    acc = c[ix["gtdb_accession"]]
                    # strip RS_/GB_ prefix for NCBI datasets accessions
                    accs.add(re.sub(r"^(RS_|GB_)", "", acc))
    print("GTDB-rep matched assemblies to screen:", len(accs), flush=True)

    query = os.path.join(args.outdir, "query_plasmids_annotated.fasta")
    nq = write_query_fasta(args.features, args.plasmids, query)
    print("query plasmids", nq, flush=True)

    summary = {"n_query_plasmids": nq, "n_assemblies_to_screen": len(accs),
               "n_assemblies_downloaded": 0, "n_query_with_screen_hit": 0,
               "n_query_containment_ge_0.9": 0, "n_query_containment_ge_0.5": 0,
               "method": "mash screen (canonical k-mers), query=plasmid, reference=GTDB R220 matched assembly",
               "note": "Bounded to GTDB R220 species-rep assemblies whose accession matched the plasmid's source assembly; other corpora and internal MAGs are not audited here."}
    if not accs:
        json.dump(summary, open(args.summary, "w"), indent=1)
        open(args.screen, "w").write("identity\tshared_hashes\tmedian_mult\tp_value\tquery_id\tquery_comment\n")
        print("no GTDB matched assemblies; wrote empty summary", flush=True)
        return

    for acc in sorted(accs):
        fna = os.path.join(gdir, acc + ".fna.gz")
        if not os.path.exists(fna):
            url = ("https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/"
                   + acc + "/download?include_annotation_type=GENOME_FASTA")
            zpath = os.path.join(gdir, acc + ".zip")
            print("  downloading", acc, flush=True)
            if not download(url, zpath):
                continue
            try:
                with zipfile.ZipFile(zpath) as z:
                    names = [n for n in z.namelist() if n.endswith(".fna") or n.endswith(".fna.gz")]
                    if not names:
                        print("  no fna in zip", acc, flush=True)
                        continue
                    names.sort(key=lambda n: -z.getinfo(n).file_size)
                    data = z.read(names[0])
                    if names[0].endswith(".gz"):
                        import gzip
                        data = gzip.decompress(data)
                    with open(fna, "wb") as o:
                        o.write(data)
            except Exception as e:
                print("  zip error", acc, e, flush=True)
                continue
        summary["n_assemblies_downloaded"] += 1
        msh = os.path.join(sdir, acc + ".msh")
        if not os.path.exists(msh):
            subprocess.run([args.mash, "sketch", "-p", "8", "-o", msh[:-4], fna],
                           check=True, stdout=subprocess.DEVNULL)

    sketches = sorted(os.path.join(sdir, f) for f in os.listdir(sdir) if f.endswith(".msh"))
    if not sketches:
        json.dump(summary, open(args.summary, "w"), indent=1)
        print("no sketches built", flush=True)
        return
    allmsh = os.path.join(args.outdir, "all_gtdb_reps.msh")
    subprocess.run([args.mash, "paste", allmsh] + sketches, check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    screen_out = os.path.join(args.outdir, "mash_screen.raw.tsv")
    with open(screen_out, "w") as o:
        subprocess.run([args.mash, "screen", "-p", "16", "-w", allmsh, query],
                       check=True, stdout=o)

    best = {}
    for line in open(screen_out):
        c = line.rstrip("\n").split("\t")
        if len(c) < 5:
            continue
        try:
            ident = float(c[0])
        except ValueError:
            continue
        qid = c[-2] if len(c) >= 5 else c[0]
        # query ID in mash screen is the accessioned query name (or index if -w gave names)
        best[qid] = max(best.get(qid, 0.0), ident)
    # map query IDs to accession by order if necessary
    qnames = []
    for line in open(query):
        if line.startswith(">"):
            qnames.append(line[1:].split()[0])
    with open(args.screen, "w") as o:
        o.write("query_id\tmax_identity\n")
        # if mash returned numeric ids, align by index
        numeric = all(k.isdigit() for k in best) and best
        for i, q in enumerate(qnames):
            if numeric:
                v = best.get(str(i), 0.0)
            else:
                v = best.get(q, 0.0)
            if v >= 0.5:
                summary["n_query_with_screen_hit"] += 1
            if v >= 0.9:
                summary["n_query_containment_ge_0.9"] += 1
            if v >= 0.5:
                summary["n_query_containment_ge_0.5"] += 1
            if v > 0:
                o.write(f"{q}\t{v:.4f}\n")
    json.dump(summary, open(args.summary, "w"), indent=1)
    print(json.dumps(summary, indent=1), flush=True)
    print("wrote", args.screen, args.summary, flush=True)


if __name__ == "__main__":
    main()
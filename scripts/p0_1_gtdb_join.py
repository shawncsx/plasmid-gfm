#!/usr/bin/env python
"""P0-1 step 2: join plasmid -> assembly metadata against GTDB R220 species reps.

GTDB R220 metadata columns used: accession, gtdb_representative, gtdb_taxonomy,
ncbi_genbank_assembly_accession, ncbi_biosample, genome_size, checkm_completeness.
(Only gtdb_representative == 't' rows count as the 67,525-genome GTDB R220 corpus
component described by the Genos-m paper.)

Outputs
  results/p0_1_gtdb_join.tsv
  results/p0_1_gtdb_summary.json
  results/p0_1_audit_clean_accessions.txt   (no assembly-level GTDB-rep match;
      this is "no detectable GTDB overlap", NOT "provably unseen")
"""
import argparse
import gzip
import json
import os
import re
from collections import defaultdict

ROOT = "/path/to/plasmid_gfm_pilot"


def norm_acc(x):
    x = (x or "").strip()
    if not x or x.upper() == "NA":
        return ""
    x = re.sub(r"^(RS_|GB_)", "", x, flags=re.I)
    x = re.sub(r"\.\d+$", "", x)
    return x.upper()


def norm_bio(x):
    x = (x or "").strip()
    if not x or x.upper() == "NA":
        return ""
    return x.upper()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--meta-map", default=f"{ROOT}/results/p0_1_meta_map.tsv")
    ap.add_argument("--gtdb-meta", default=f"{ROOT}/audit/bac120_metadata_r220.tsv.gz")
    ap.add_argument("--out", default=f"{ROOT}/results/p0_1_gtdb_join.tsv")
    ap.add_argument("--summary", default=f"{ROOT}/results/p0_1_gtdb_summary.json")
    ap.add_argument("--clean", default=f"{ROOT}/results/p0_1_audit_clean_accessions.txt")
    ap.add_argument("--include-all-gtdb", action="store_true",
                    help="do not restrict to gtdb_representative == t")
    args = ap.parse_args()
    if not os.path.exists(args.gtdb_meta):
        raise SystemExit(f"missing GTDB metadata: {args.gtdb_meta}")

    by_acc, by_bio = {}, {}
    opener = gzip.open if args.gtdb_meta.endswith(".gz") else open
    n_rows = n_rep = 0
    with opener(args.gtdb_meta, "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        col = {k: i for i, k in enumerate(hdr)}
        need = ["accession", "gtdb_representative", "gtdb_taxonomy",
                "ncbi_genbank_assembly_accession", "ncbi_biosample",
                "genome_size", "checkm_completeness"]
        for k in need:
            if k not in col:
                raise SystemExit(f"GTDB column missing: {k}; header={hdr[:20]}")
        for line in f:
            n_rows += 1
            c = line.rstrip("\n").split("\t")
            if len(c) <= max(col[k] for k in need):
                continue
            rep = c[col["gtdb_representative"]].strip()
            if not args.include_all_gtdb and rep != "t":
                continue
            n_rep += 1
            row = {
                "gtdb_accession": c[col["accession"]],
                "gtdb_representative": rep,
                "gtdb_taxonomy": c[col["gtdb_taxonomy"]],
                "ncbi_assembly": c[col["ncbi_genbank_assembly_accession"]],
                "ncbi_biosample": c[col["ncbi_biosample"]],
                "genome_size": c[col["genome_size"]],
                "checkm_completeness": c[col["checkm_completeness"]],
            }
            k1 = norm_acc(row["gtdb_accession"])
            if k1:
                by_acc[k1] = row
            k2 = norm_acc(row["ncbi_assembly"])
            if k2:
                by_acc.setdefault(k2, row)
            for b in re.split(r"[,; ]+", row["ncbi_biosample"] or ""):
                kb = norm_bio(b)
                if kb:
                    by_bio.setdefault(kb, row)
    print(f"GTDB rows read={n_rows} reps_kept={n_rep} acc_keys={len(by_acc)} bio_keys={len(by_bio)}", flush=True)

    with open(args.meta_map) as f:
        r = f.readline().rstrip("\n").split("\t")
        idx = {k: i for i, k in enumerate(r)}
        rows = [line.rstrip("\n").split("\t") for line in f if line.strip()]

    out_rows = []
    stats = {"n_plasmids": 0, "n_with_assembly": 0, "n_gtdb_hit_assembly": 0,
             "n_gtdb_hit_biosample": 0, "n_gtdb_hit_any": 0,
             "per_genus": defaultdict(lambda: {"n": 0, "hit": 0})}
    clean = []
    for c in rows:
        acc = c[idx["plasmid_acc"]]
        genus = c[idx["host_genus"]] if "host_genus" in idx else "NA"
        asm_acc = c[idx["assembly_accession"]] if "assembly_accession" in idx else ""
        bio = c[idx["biosample"]] if "biosample" in idx else ""
        hit, how = None, "none"
        if norm_acc(asm_acc) and norm_acc(asm_acc) in by_acc:
            hit, how = by_acc[norm_acc(asm_acc)], "assembly"
        elif norm_bio(bio) and norm_bio(bio) in by_bio:
            hit, how = by_bio[norm_bio(bio)], "biosample"
        stats["n_plasmids"] += 1
        if asm_acc and asm_acc != "NA":
            stats["n_with_assembly"] += 1
        if how == "assembly":
            stats["n_gtdb_hit_assembly"] += 1
        elif how == "biosample":
            stats["n_gtdb_hit_biosample"] += 1
        if hit:
            stats["n_gtdb_hit_any"] += 1
        stats["per_genus"][genus]["n"] += 1
        if hit:
            stats["per_genus"][genus]["hit"] += 1
        else:
            clean.append(acc)
        out_rows.append([acc, genus, asm_acc, bio, how,
                         hit["gtdb_accession"] if hit else "NA",
                         hit["gtdb_taxonomy"] if hit else "NA",
                         hit["genome_size"] if hit else "NA",
                         hit["checkm_completeness"] if hit else "NA",
                         hit["ncbi_assembly"] if hit else "NA"])

    with open(args.out, "w") as f:
        f.write("\t".join(["plasmid_acc", "host_genus", "assembly_accession", "biosample",
                           "gtdb_match", "gtdb_accession", "gtdb_taxonomy", "genome_size",
                           "checkm_completeness", "gtdb_ncbi_assembly"]) + "\n")
        for row in out_rows:
            f.write("\t".join(str(x) for x in row) + "\n")
    with open(args.clean, "w") as f:
        for a in clean:
            f.write(a + "\n")

    for g, v in stats["per_genus"].items():
        v["frac"] = round(v["hit"] / v["n"], 4) if v["n"] else None
    stats["per_genus"] = dict(sorted(stats["per_genus"].items(), key=lambda kv: (-kv[1]["n"], kv[0])))
    stats["frac_hit_any"] = round(stats["n_gtdb_hit_any"] / stats["n_plasmids"], 4) if stats["n_plasmids"] else None
    stats["n_clean"] = len(clean)
    stats["note"] = ("Assembly/biosample metadata match to GTDB R220 species representatives only. "
                     "No hit means no detectable overlap in this audited component, not provably unseen. "
                     "Public human-associated genomes and 89,320 internal MAGs were not all auditable.")
    json.dump(stats, open(args.summary, "w"), indent=1)
    print(json.dumps({k: v for k, v in stats.items() if k != "per_genus"}, indent=1), flush=True)
    print("wrote", args.out, args.summary, args.clean, flush=True)


if __name__ == "__main__":
    main()
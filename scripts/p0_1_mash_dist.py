#!/usr/bin/env python
"""P0-1 sequence-level (bounded): Mash containment of each annotated plasmid in
its matched GTDB R220 species-rep assembly, using mash dist pairings.

For every plasmid with an assembly accession match in p0_1_gtdb_join.tsv we
compute shared canonical 21-mer hashes between the plasmid sketch and the
matched assembly sketch (sketch size 1000): containment = shared/1000.
Also reports max containment against any of the screened 62 assemblies.
"""
import json, os, re, subprocess
from collections import defaultdict

ROOT = "/path/to/plasmid_gfm_pilot"
MASH = "/path/to/home/phylo_preanalysis/env/bin/mash"


def norm(x):
    x = re.sub(r"^(RS_|GB_)", "", (x or "").strip(), flags=re.I)
    return x


def main():
    md = f"{ROOT}/audit/mash"
    qfa = f"{md}/query_plasmids_annotated.fasta"
    qmsh = f"{md}/query_plasmids.msh"
    allmsh = f"{md}/all_gtdb_reps.msh"
    if not os.path.exists(qmsh):
        subprocess.run([MASH, "sketch", "-i", "-p", "16", "-s", "1000", "-o", qmsh[:-4], qfa], check=True)
        qmsh = qmsh[:-4] + ".msh"
    out = f"{md}/mash_dist.tsv"
    with open(out, "w") as o:
        subprocess.run([MASH, "dist", "-p", "16", qmsh, allmsh], check=True, stdout=o)

    # matched source assembly per plasmid from join table
    join = f"{ROOT}/results/p0_1_gtdb_join.tsv"
    matched = {}
    genus = {}
    with open(join) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix = {k: i for i, k in enumerate(hdr)}
        for line in f:
            c = line.rstrip("\n").split("\t")
            genus[c[ix["plasmid_acc"]]] = c[ix["host_genus"]]
            if c[ix["gtdb_match"]] != "none":
                matched[c[ix["plasmid_acc"]]] = norm(c[ix["gtdb_accession"]])
    # parse mash dist: distance pvalue mult shared qid qcomment rid rcomment
    records = []
    for line in open(out):
        c = line.rstrip("\n").split("\t")
        # mash dist format: query, reference, distance, p-value, shared/denom
        if len(c) < 5:
            continue
        try:
            qid = c[0].split()[0]
            rid = os.path.basename(c[1]).split(".fna")[0]
            dist, pval = float(c[2]), float(c[3])
            num, den = c[4].split("/")
            shared, ds = int(num), int(den)
        except Exception:
            continue
        records.append({"qid": qid, "rid": rid, "dist": dist, "p_value": pval,
                        "mult": "", "shared": shared, "sketch_denom": ds,
                        "containment": shared / float(ds)})
    by_q = defaultdict(list)
    for r in records:
        by_q[r["qid"]].append(r)

    rows = []
    summary = {"n_plasmids_annotated": len(genus), "n_plasmid_with_join_assembly": len(matched),
               "n_assemblies_screened": 62, "sketch_size": 1000,
               "method": "mash dist (canonical 21-mer hashes, sketch size 1000); containment = shared/1000",
               "matched_pair": {"n": 0, "ge_0.9": 0, "ge_0.5": 0, "gt_0": 0,
                                "per_genus": {}},
               "any_screened_assembly": {"n": 0, "ge_0.9": 0, "ge_0.5": 0, "gt_0": 0},
               "note": "Bounded to GTDB R220 species-rep assemblies matched by accession/biosample metadata; other corpora (UHGG/AWI-Gen2/gcMeta/IMGG/CGR/HROM/PMGV/PMDB), phages and internal MAGs are not audited here. No hit means no detectable k-mer containment in audited genomes, not provably unseen."}
    pg = defaultdict(lambda: {"n_matched": 0, "ge_0.5": 0, "ge_0.9": 0, "gt_0": 0})
    for acc, asm in matched.items():
        qrows = by_q.get(acc, [])
        m = [r for r in qrows if r["rid"] == asm]
        best_m = max(m, key=lambda r: r["shared"]) if m else None
        best_any = max(qrows, key=lambda r: r["shared"]) if qrows else None
        g = genus.get(acc, "NA")
        pg[g]["n_matched"] += 1
        summary["matched_pair"]["n"] += 1
        if best_m and best_m["shared"] > 0:
            summary["matched_pair"]["gt_0"] += 1
            pg[g]["gt_0"] += 1
        if best_m and best_m["containment"] >= 0.5:
            summary["matched_pair"]["ge_0.5"] += 1
            pg[g]["ge_0.5"] += 1
        if best_m and best_m["containment"] >= 0.9:
            summary["matched_pair"]["ge_0.9"] += 1
            pg[g]["ge_0.9"] += 1
        if best_any:
            summary["any_screened_assembly"]["n"] += 1
            if best_any["shared"] > 0:
                summary["any_screened_assembly"]["gt_0"] += 1
            if best_any["containment"] >= 0.5:
                summary["any_screened_assembly"]["ge_0.5"] += 1
            if best_any["containment"] >= 0.9:
                summary["any_screened_assembly"]["ge_0.9"] += 1
        rows.append({
            "plasmid_acc": acc, "host_genus": g, "matched_assembly": asm,
            "matched_shared": best_m["shared"] if best_m else 0,
            "matched_containment": best_m["containment"] if best_m else 0.0,
            "matched_dist": best_m["dist"] if best_m else "",
            "best_any_assembly": best_any["rid"] if best_any else "",
            "best_any_shared": best_any["shared"] if best_any else 0,
            "best_any_containment": best_any["containment"] if best_any else 0.0,
        })
    summary["matched_pair"]["per_genus"] = dict(pg)
    with open(f"{ROOT}/results/p0_1_mash_pair_summary.json", "w") as f:
        json.dump(summary, f, indent=1)
    with open(f"{ROOT}/results/p0_1_mash_screen.tsv", "w") as f:
        f.write("plasmid_acc\thost_genus\tmatched_assembly\tmatched_shared\tmatched_containment\tmatched_dist\tbest_any_assembly\tbest_any_shared\tbest_any_containment\n")
        for r in rows:
            f.write("\t".join(str(r[k]) for k in r) + "\n")
    # also write concise legacy summary keys expected by downstream/readers
    legacy = {"n_query_plasmids": len(genus), "n_assemblies_to_screen": 62,
              "n_assemblies_downloaded": 62,
              "n_query_with_screen_hit": summary["matched_pair"]["gt_0"],
              "n_query_containment_ge_0.9": summary["matched_pair"]["ge_0.9"],
              "n_query_containment_ge_0.5": summary["matched_pair"]["ge_0.5"],
              "method": summary["method"], "note": summary["note"]}
    with open(f"{ROOT}/results/p0_1_mash_summary.json", "w") as f:
        json.dump(legacy, f, indent=1)
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
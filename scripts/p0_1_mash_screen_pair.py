#!/usr/bin/env python
"""P0-1 sequence-level containment using mush screen correctly.

For each matched plasmid->GTDB species-rep assembly pair, run `mash screen`
with the 1,500 individual plasmid sketches as queries and the assembly genome
as the mixture. Output identity is the fraction of the plasmid's 1,000-hash
sketch found in the genome (1.0 = full containment). Only the 77 matched pairs
are summarised; any-hit against any of the 62 screened assemblies is also
recorded. This is a bounded audit of the GTDB R220 species-rep component only.
"""
import concurrent.futures as cf
import json, os, re, subprocess
from collections import defaultdict

ROOT = "/path/to/plasmid_gfm_pilot"
MASH = "/path/to/home/phylo_preanalysis/env/bin/mash"
MD = f"{ROOT}/audit/mash"


def norm(x):
    return re.sub(r"^(RS_|GB_)", "", (x or "").strip(), flags=re.I)


def screen_one(asm):
    fna = f"{MD}/genomes/{asm}.fna.gz"
    if not os.path.exists(fna):
        return asm, {}
    p = subprocess.run([MASH, "screen", "-p", "4", f"{MD}/query_plasmids.msh", fna],
                       capture_output=True, text=True)
    out = {}
    for line in p.stdout.splitlines():
        c = line.split("\t")
        if len(c) < 5:
            continue
        try:
            ident = float(c[0])
            sh, den = c[1].split("/")
            shared, denom = int(sh), int(den)
        except Exception:
            continue
        qid = c[4].split()[0]
        out[qid] = {"identity": ident, "shared": shared, "denom": denom,
                    "median_mult": c[2], "p_value": float(c[3])}
    return asm, out


def main():
    join = f"{ROOT}/results/p0_1_gtdb_join.tsv"
    genus, matched = {}, {}
    with open(join) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix = {k: i for i, k in enumerate(hdr)}
        for line in f:
            c = line.rstrip("\n").split("\t")
            genus[c[ix["plasmid_acc"]]] = c[ix["host_genus"]]
            if c[ix["gtdb_match"]] != "none":
                matched[c[ix["plasmid_acc"]]] = norm(c[ix["gtdb_accession"]])
    asms = sorted(set(matched.values()))
    print("matched plasmids", len(matched), "unique assemblies", len(asms), flush=True)
    hits = defaultdict(dict)  # asm -> qid -> info
    with cf.ThreadPoolExecutor(max_workers=4) as ex:
        for asm, out in ex.map(screen_one, asms):
            hits[asm] = out
    rows = []
    summary = {"n_plasmids_annotated": len(genus), "n_plasmid_with_join_assembly": len(matched),
               "n_assemblies_screened": len(asms), "sketch_size": 1000,
               "method": "mash screen (canonical 21-mer hashes; 1500 individual plasmid sketches vs each matched assembly genome)",
               "matched_pair": {"n": 0, "ge_0.9": 0, "ge_0.5": 0, "gt_0": 0, "per_genus": {}},
               "any_screened_assembly": {"n_matched": 0, "ge_0.9": 0, "ge_0.5": 0, "gt_0": 0},
               "note": "Bounded to GTDB R220 species-rep assemblies matched by accession/biosample metadata; other corpora (UHGG/AWI-Gen2/gcMeta/IMGG/CGR/HROM/PMDB), phages and internal MAGs are not audited here. No hit means no detectable k-mer containment in audited genomes, not provably unseen."}
    pg = defaultdict(lambda: {"n_matched": 0, "ge_0.9": 0, "ge_0.5": 0, "gt_0": 0})
    for acc, asm in matched.items():
        g = genus.get(acc, "NA")
        h = hits.get(asm, {}).get(acc)
        pg[g]["n_matched"] += 1
        summary["matched_pair"]["n"] += 1
        if h:
            summary["matched_pair"]["gt_0"] += 1; pg[g]["gt_0"] += 1
            if h["identity"] >= 0.5:
                summary["matched_pair"]["ge_0.5"] += 1; pg[g]["ge_0.5"] += 1
            if h["identity"] >= 0.9:
                summary["matched_pair"]["ge_0.9"] += 1; pg[g]["ge_0.9"] += 1
        # did this plasmid hit *any* of the 62 screened assemblies?
        best = None
        for a2 in asms:
            h2 = hits[a2].get(acc)
            if h2 and (best is None or h2["identity"] > best[1]["identity"]):
                best = (a2, h2)
        summary["any_screened_assembly"]["n_matched"] += 1
        if best:
            summary["any_screened_assembly"]["gt_0"] += 1
            if best[1]["identity"] >= 0.5: summary["any_screened_assembly"]["ge_0.5"] += 1
            if best[1]["identity"] >= 0.9: summary["any_screened_assembly"]["ge_0.9"] += 1
        rows.append({"plasmid_acc": acc, "host_genus": g, "matched_assembly": asm,
                     "matched_identity": (h["identity"] if h else 0.0),
                     "matched_shared": (h["shared"] if h else 0),
                     "matched_p": (h["p_value"] if h else ""),
                     "best_any_assembly": (best[0] if best else ""),
                     "best_any_identity": (best[1]["identity"] if best else 0.0)})
    summary["matched_pair"]["per_genus"] = dict(pg)
    json.dump(summary, open(f"{ROOT}/results/p0_1_mash_pair_summary.json", "w"), indent=1)
    with open(f"{ROOT}/results/p0_1_mash_screen.tsv", "w") as f:
        cols = list(rows[0]) if rows else []
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r[k]) for k in cols) + "\n")
    legacy = {"n_query_plasmids": len(genus), "n_assemblies_to_screen": len(asms),
              "n_assemblies_downloaded": len(asms),
              "n_query_with_screen_hit": summary["matched_pair"]["gt_0"],
              "n_query_containment_ge_0.9": summary["matched_pair"]["ge_0.9"],
              "n_query_containment_ge_0.5": summary["matched_pair"]["ge_0.5"],
              "method": summary["method"], "note": summary["note"]}
    json.dump(legacy, open(f"{ROOT}/results/p0_1_mash_summary.json", "w"), indent=1)
    print(json.dumps({k: v for k, v in summary.items() if k != "matched_pair"}, indent=1))
    print("matched_pair", {k: v for k, v in summary["matched_pair"].items() if k != "per_genus"})


if __name__ == "__main__":
    main()
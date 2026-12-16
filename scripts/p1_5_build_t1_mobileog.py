#!/usr/bin/env python
"""P1-5 step 2: rebuild T1 (2 kb mobile-element boundary vs housekeeping
boundary) from mobileOG-db protein-homology labels instead of product-string
keywords. Mirrors the CARD-defined rebuild geometry (cap 6/class/plasmid,
seed 0, 2 kb, pad 1050).

Usage:
  python p1_5_build_t1_mobileog.py <mobileog_hits.tsv> [out_tag]
Outputs:
  audit/<out_tag>.fasta, audit/<out_tag>.tsv
  results/p1_5_mobileog_t1_summary.json
"""
import json
import os
import random
import sys
from collections import defaultdict

ROOT = "/path/to/plasmid_gfm_pilot"
W = 2000
CAP = 6
HOLD = ["Klebsiella", "Staphylococcus", "Enterococcus", "Levilactobacillus",
        "Acinetobacter", "Escherichia", "Borreliella"]
ARG_KW = ("beta-lactamase", "aminoglycoside", "tetracycline", "macrolide", "quinolone",
          "sulfonamide", "chloramphenicol", "vancomycin", "colistin", "fosfomycin",
          "trimethoprim", "streptomycin", "kanamycin", "gentamicin", "erythromycin",
          "beta-lactam", "bla", "aac", "aph", "aad", "sul", "dfr", "cat", "qnr", "mph",
          "mef", "erm", "tet", "oxa", "kpc", "ndm", "ctx-m", "tem-", "shv", "van",
          "mcr", "fos", "aar", "rmt", "ant(", "aph(", "lnu", "vga", "optr", "pbp")
MOB_KW = ("transposase", "integrase", "relaxase", "mobc", "moba", "mobl", "mobq", "tral",
          "trb", "conjugal", "resolvase", "recombinase", "is element", "insertion sequence")


def read_fasta(path):
    head, buf = None, []
    for line in open(path):
        if line.startswith(">"):
            if head is not None:
                yield head, "".join(buf).upper()
            head, buf = line[1:].strip(), []
        else:
            buf.append(line.strip())
    if head is not None:
        yield head, "".join(buf).upper()


def merge(iv):
    iv = sorted(iv)
    out = []
    for s, e in iv:
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def cov(u, s, e):
    if e <= s:
        return 0.0
    tot = 0
    for a, b in u:
        lo, hi = max(a, s), min(b, e)
        if hi > lo:
            tot += hi - lo
    return tot / (e - s)


def load_hits(path, pid_min=40.0, aln_min=30, ev_max=1e-5):
    hits = defaultdict(list)
    n = 0
    for line in open(path):
        c = line.rstrip("\n").split("\t")
        if len(c) < 11:
            continue
        try:
            q = c[0]; pid = float(c[2]); aln = float(c[3])
            qs = int(c[4]); qe = int(c[5]); ev = float(c[8])
        except ValueError:
            continue
        if ev > ev_max or pid < pid_min or aln < aln_min:
            continue
        lo, hi = min(qs, qe), max(qs, qe)
        hits[q].append((lo, hi))
        n += 1
    print("hits kept", n, "plasmids with hits", len(hits), flush=True)
    return {k: merge(v) for k, v in hits.items()}


def is_arg(p):
    p = (p or "").lower()
    return any(k in p for k in ARG_KW) and not any(k in p for k in MOB_KW)


def is_mob(p):
    p = (p or "").lower()
    return any(k in p for k in MOB_KW)


def main():
    hits_path = sys.argv[1]
    tag = sys.argv[2] if len(sys.argv) > 2 else "t1m_2k"
    hits = load_hits(hits_path)
    raw = json.load(open(f"{ROOT}/data2/features/features2.json"))
    feats = {}
    for k, v in raw.items():
        acc = k.replace("ref|", "").strip("|")
        fl = []
        for it in v:
            try:
                s, e = int(it[0]), int(it[1])
            except Exception:
                continue
            if s > e:
                s, e = e, s
            fl.append((s, e, it[2], it[3] if len(it) > 3 else ""))
        feats[acc] = fl
    gm = {}
    for line in open(f"{ROOT}/data2/meta_plasmids.jsonl"):
        d = json.loads(line)
        hd = d.get("header", "").split()
        gm[d["accession"]] = hd[1] if len(hd) > 1 else "NA"

    os.makedirs(f"{ROOT}/audit", exist_ok=True)
    fa = open(f"{ROOT}/audit/{tag}.fasta", "w")
    ts = open(f"{ROOT}/audit/{tag}.tsv", "w")
    ts.write("idx\tacc\tpos\tlabel\tgc\n")
    rng = random.Random(0)
    idx = 0
    n_pl = 0
    counts = defaultdict(lambda: [0, 0])  # genus -> [neg,pos]
    covs_pos, covs_neg = [], []
    for head, seq in read_fasta(f"{ROOT}/data2/plasmids.fasta"):
        acc = head.split()[0]
        if acc not in feats:
            continue
        L = len(seq)
        fl = [(s, e, k, p) for s, e, k, p in feats[acc]
              if k == "CDS" and 300 < e - s < 20000]
        if not fl:
            continue
        u = hits.get(acc, [])
        pos, neg = [], []
        for s, e, k, p in fl:
            c = cov(u, s, e) if u else 0.0
            for pt in (s, e):
                if not (W // 2 + 50 < pt < L - W // 2 - 50):
                    continue
                if c >= 0.5:
                    pos.append(pt); covs_pos.append(c)
                elif c <= 0.1 and not is_arg(p) and not is_mob(p):
                    neg.append(pt); covs_neg.append(c)
        if not pos or not neg:
            continue
        n_pl += 1
        rng.shuffle(pos); rng.shuffle(neg)
        k = min(len(pos), len(neg), CAP)
        for lab, pts in ((1, pos[:k]), (0, neg[:k])):
            for pt in pts:
                w = seq[pt - W // 2:pt + W // 2]
                if len(w) < W or w.count("N") > 0.05 * W:
                    continue
                g = (w.count("G") + w.count("C")) / W
                fa.write(f">{tag}|{acc}|{pt}|{lab}\n{w}\n")
                ts.write(f"{idx}\t{acc}\t{pt}\t{lab}\t{g:.4f}\n")
                idx += 1
                g_name = gm.get(acc, "NA")
                counts[g_name][lab] += 1
    fa.close(); ts.close()
    per_genus = {g: {"n": v[0] + v[1], "pos": v[1], "neg": v[0],
                     "holdout7": g in HOLD} for g, v in sorted(counts.items())}
    summary = {"tag": tag, "hits_tsv": hits_path, "n_plasmids": n_pl, "n_windows": idx,
               "n_pos": sum(v[1] for v in counts.values()),
               "n_neg": sum(v[0] for v in counts.values()),
               "mean_cov_pos": float(sum(covs_pos) / len(covs_pos)) if covs_pos else None,
               "mean_cov_neg": float(sum(covs_neg) / len(covs_neg)) if covs_neg else None,
               "per_genus": per_genus}
    json.dump(summary, open(f"{ROOT}/results/p1_5_mobileog_t1_summary.json", "w"), indent=1)
    print(json.dumps({k: v for k, v in summary.items() if k != "per_genus"}, indent=1), flush=True)
    print("saved", f"{ROOT}/audit/{tag}.{{fasta,tsv}}", flush=True)


if __name__ == "__main__":
    main()
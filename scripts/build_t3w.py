#!/usr/bin/env python
"""T3 的窗口尺度消融：2kb 窗口重建同一任务（ARG 边界 vs 管家基因边界）。"""
import json, random

ROOT = "/path/to/plasmid_gfm_pilot"
W = 2000
ARG_KW = ("beta-lactamase", "aminoglycoside", "tetracycline", "macrolide", "quinolone",
          "sulfonamide", "chloramphenicol", "vancomycin", "colistin", "fosfomycin",
          "trimethoprim", "streptomycin", "kanamycin", "gentamicin", "erythromycin",
          "beta-lactam", "bla", "aac", "aph", "aad", "sul", "dfr", "cat", "qnr", "mph",
          "mef", "erm", "tet", "oxa", "kpc", "ndm", "ctx-m", "tem-", "shv", "van",
          "mcr", "fos", "aar", "rmt", "ant(", "aph(", "lnu", "vga", "optr", "pbp")
MOB_KW = ("transposase", "integrase", "relaxase", "mobc", "moba", "mobl", "mobq", "tral",
          "trb", "conjugal", "resolvase", "recombinase", "is element", "insertion sequence")


def read_fasta(path):
    name, buf = None, []
    for line in open(path):
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(buf).upper()
            name, buf = line[1:].strip(), []
        else:
            buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf).upper()


def main():
    raw = json.load(open(f"{ROOT}/data2/features/features2.json"))
    feats = {k.replace("ref|", "").strip("|"): v for k, v in raw.items()}
    rng = random.Random(0)
    fa = open(f"{ROOT}/data2/t3w.fasta", "w")
    tsv = open(f"{ROOT}/data2/t3w.tsv", "w")
    tsv.write("idx\tacc\tpos\tlabel\tgc\n")
    idx = 0
    n = 0
    for head, seq in read_fasta(f"{ROOT}/data2/plasmids.fasta"):
        acc = head.split()[0]
        if acc not in feats:
            continue
        L = len(seq)
        fl = [(s, e, k, p) for s, e, k, p in feats[acc] if k == "CDS" and 300 < e - s < 20000]
        arg = [(s, e) for s, e, _, p in fl if any(x in (p or "").lower() for x in ARG_KW)
               and not any(x in (p or "").lower() for x in MOB_KW)]
        hou = [(s, e) for s, e, _, p in fl if not any(x in (p or "").lower() for x in ARG_KW + MOB_KW)]
        ab = [p for s, e in arg for p in (s, e) if W // 2 + 50 < p < L - W // 2 - 50]
        hb = [p for s, e in hou for p in (s, e) if W // 2 + 50 < p < L - W // 2 - 50]
        rng.shuffle(ab); rng.shuffle(hb)
        k = min(len(ab), len(hb), 6)
        for lab, pts in ((1, ab[:k]), (0, hb[:k])):
            for p in pts:
                w = seq[p - W // 2:p + W // 2]
                if len(w) < W or w.count("N") > 0.05 * W:
                    continue
                g = (w.count("G") + w.count("C")) / W
                fa.write(f">T3w|{acc}|{p}|{lab}\n{w}\n")
                tsv.write(f"{idx}\t{acc}\t{p}\t{lab}\t{g:.4f}\n")
                idx += 1
        n += 1
    fa.close(); tsv.close()
    print("plasmids", n, "windows", idx)


if __name__ == "__main__":
    main()
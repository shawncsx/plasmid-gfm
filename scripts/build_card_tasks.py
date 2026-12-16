#!/usr/bin/env python
"""用 CARD 同源命中独立定义 2kb ARG 任务（T2c 内部 / T3c 边界）：
positive = 与 CARD 命中覆盖 >=50% 的 CDS；negative = keyword 非 ARG 非 MOB 且 CARD 覆盖 <=10% 的 CDS。
采样规则与原 build_win2k/build_t3w 一致（每质粒每类 cap 6，seed 0，W=2000）。
用法: python build_card_tasks.py build   # 写 data2/t2c.*, t3c.* 并打印统计
"""
import json
import random
import sys
from collections import defaultdict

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
    tot = 0
    for a, b in u:
        lo, hi = max(a, s), min(b, e)
        if hi > lo:
            tot += hi - lo
    return tot / max(1, e - s)


def main():
    raw_hits = defaultdict(list)
    for line in open(f"{ROOT}/card/card_hits.tsv"):
        c = line.rstrip("\n").split("\t")
        try:
            pid = float(c[2]); aln = float(c[3]); qs = int(c[4]); qe = int(c[5]); ev = float(c[8])
        except Exception:
            continue
        if ev > 1e-5 or pid < 40 or aln < 30:
            continue
        raw_hits[c[0]].append((min(qs, qe), max(qs, qe)))
    hits = {k: merge(v) for k, v in raw_hits.items()}

    raw = json.load(open(f"{ROOT}/data2/features/features2.json"))
    feats = {k.replace("ref|", "").strip("|"): v for k, v in raw.items()}

    gm = {}
    for line in open(f"{ROOT}/data2/meta_plasmids.jsonl"):
        d = json.loads(line)
        hd = d.get("header", "").split()
        gm[d["accession"]] = hd[1] if len(hd) > 1 else "NA"

    rng = random.Random(0)
    fas = {t: open(f"{ROOT}/data2/{t}.fasta", "w") for t in ("t2c", "t3c")}
    tsvs = {t: open(f"{ROOT}/data2/{t}.tsv", "w") for t in ("t2c", "t3c")}
    for t in tsvs:
        tsvs[t].write("idx\tacc\tpos\tlabel\tgc\n")
    idx = {"t2c": 0, "t3c": 0}
    per_genus = defaultdict(lambda: {"pos": 0, "neg": 0})
    n_pl = 0
    for head, seq in read_fasta(f"{ROOT}/data2/plasmids.fasta"):
        acc = head.split()[0]
        if acc not in feats:
            continue
        L = len(seq)
        fl = []
        for it in feats[acc]:
            try:
                s, e = int(it[0]), int(it[1])
            except Exception:
                continue
            if s > e:
                s, e = e, s
            if it[2] == "CDS" and 300 < e - s < 20000:
                fl.append((s, e, it[3] or ""))
        if not fl:
            continue
        n_pl += 1
        u = hits.get(acc, [])
        pos_cds = [(s, e) for s, e, p in fl if cov(u, s, e) >= 0.5]
        neg_cds = [(s, e) for s, e, p in fl
                   if not any(k in p.lower() for k in ARG_KW + MOB_KW) and cov(u, s, e) <= 0.1]
        g = gm.get(acc, "NA")
        for tag, mode in (("t2c", "mid"), ("t3c", "bnd")):
            if mode == "mid":
                pos = [(s + e) // 2 for s, e in pos_cds]
                neg = [(s + e) // 2 for s, e in neg_cds]
            else:
                pos = [p for s, e in pos_cds for p in (s, e)]
                neg = [p for s, e in neg_cds for p in (s, e)]
            pad = W // 2 + 50
            pos = [p for p in pos if pad < p < L - pad]
            neg = [p for p in neg if pad < p < L - pad]
            rng.shuffle(pos); rng.shuffle(neg)
            k = min(len(pos), len(neg), 6)
            for lab, pts in ((1, pos[:k]), (0, neg[:k])):
                for p in pts:
                    w = seq[p - W // 2:p + W // 2]
                    if len(w) < W or w.count("N") > 0.05 * W:
                        continue
                    gc = (w.count("G") + w.count("C")) / W
                    fas[tag].write(f">{tag}|{acc}|{p}|{lab}\n{w}\n")
                    tsvs[tag].write(f"{idx[tag]}\t{acc}\t{p}\t{lab}\t{gc:.4f}\n")
                    idx[tag] += 1
                    per_genus[g]["pos" if lab == 1 else "neg"] += 1
    for f in list(fas.values()) + list(tsvs.values()):
        f.close()
    print("plasmids", n_pl, "windows", idx)
    HOLD = ["Klebsiella", "Staphylococcus", "Enterococcus", "Levilactobacillus",
            "Acinetobacter", "Escherichia", "Borreliella"]
    print("holdout genus windows (pos/neg):")
    for g in HOLD:
        print(" ", g, per_genus[g]["pos"], per_genus[g]["neg"])
    npos = sum(v["pos"] for v in per_genus.values())
    nneg = sum(v["neg"] for v in per_genus.values())
    print("total pos/neg", npos, nneg, "genera with >=1 pos", sum(1 for v in per_genus.values() if v["pos"] > 0))


if __name__ == "__main__":
    main()
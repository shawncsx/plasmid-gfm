#!/usr/bin/env python
"""检查 keyword ARG 标注的可疑词（pbp/cat/van 等）在各属的分布与 CARD 确认率。"""
import json
from collections import Counter, defaultdict

ROOT = "/path/to/plasmid_gfm_pilot"
ARG_KW = ("beta-lactamase", "aminoglycoside", "tetracycline", "macrolide", "quinolone",
          "sulfonamide", "chloramphenicol", "vancomycin", "colistin", "fosfomycin",
          "trimethoprim", "streptomycin", "kanamycin", "gentamicin", "erythromycin",
          "beta-lactam", "bla", "aac", "aph", "aad", "sul", "dfr", "cat", "qnr", "mph",
          "mef", "erm", "tet", "oxa", "kpc", "ndm", "ctx-m", "tem-", "shv", "van",
          "mcr", "fos", "aar", "rmt", "ant(", "aph(", "lnu", "vga", "optr", "pbp")
MOB_KW = ("transposase", "integrase", "relaxase", "mobc", "moba", "mobl", "mobq", "tral",
          "trb", "conjugal", "resolvase", "recombinase", "is element", "insertion sequence")
HOLD = {"Klebsiella", "Staphylococcus", "Enterococcus", "Levilactobacillus",
        "Acinetobacter", "Escherichia", "Borreliella"}


def which_kw(p):
    p = (p or "").lower()
    return [k for k in ARG_KW if k in p]


gm = {}
for line in open(f"{ROOT}/data2/meta_plasmids.jsonl"):
    d = json.loads(line)
    hd = d.get("header", "").split()
    gm[d["accession"]] = hd[1] if len(hd) > 1 else "NA"

raw = json.load(open(f"{ROOT}/data2/features/features2.json"))
feats = {k.replace("ref|", "").strip("|"): v for k, v in raw.items()}

# 读 CARD hits -> 覆盖
hits = defaultdict(list)
for line in open(f"{ROOT}/card/card_hits.tsv"):
    c = line.rstrip("\n").split("\t")
    try:
        pid = float(c[2]); aln = float(c[3]); qs = int(c[4]); qe = int(c[5]); ev = float(c[8])
    except Exception:
        continue
    if ev > 1e-5 or pid < 40 or aln < 30:
        continue
    hits[c[0]].append((min(qs, qe), max(qs, qe)))


def cov(acc, s, e):
    tot = 0
    for a, b in hits.get(acc, []):
        lo, hi = max(a, s), min(b, e)
        if hi > lo:
            tot += hi - lo
    return tot / max(1, e - s)


# 全量 CDS 阳性（非移动）的 keyword 词分布 & CARD 确认率
by_kw = Counter(); by_kw_conf = Counter()
by_genus = defaultdict(lambda: [0, 0])
top_prod = Counter(); top_prod_conf = Counter()
for acc, fl in feats.items():
    g = gm.get(acc, "NA")
    for it in fl:
        if it[2] != "CDS":
            continue
        try:
            s, e = int(it[0]), int(it[1])
        except Exception:
            continue
        if s > e:
            s, e = e, s
        if not (300 < e - s < 20000):
            continue
        p = it[3] or ""
        pl = p.lower()
        if not any(k in pl for k in ARG_KW) or any(k in pl for k in MOB_KW):
            continue
        kws = which_kw(p)
        conf = cov(acc, s, e) >= 0.5
        for k in kws:
            by_kw[k] += 1
            if conf:
                by_kw_conf[k] += 1
        by_genus[g][0] += 1
        if conf:
            by_genus[g][1] += 1
        # 产物首词统计
        key = " ".join(p.split()[:3]).lower()
        top_prod[key] += 1
        if conf:
            top_prod_conf[key] += 1

print("== keyword hit counts / CARD-confirmed ==")
for k, n in by_kw.most_common():
    print(f"{k:18s} {n:5d} conf={by_kw_conf[k]:4d} rate={by_kw_conf[k]/n:.2f}")
print("\n== holdout genera CDS positives / confirmed ==")
for g in sorted(HOLD):
    n, c = by_genus[g]
    print(f"{g:20s} {n:4d} conf={c:4d} rate={c/max(1,n):.2f}")
print("\n== top products (unconfirmed first) ==")
unconf = [(k, top_prod[k] - top_prod_conf.get(k, 0), top_prod[k]) for k in top_prod]
for k, u, n in sorted(unconf, key=lambda x: -x[1])[:30]:
    print(f"{u:4d}/{n:4d}  {k[:110]}")
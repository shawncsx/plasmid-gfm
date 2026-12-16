#!/usr/bin/env python
"""三个边界级下游任务（每质粒内正负配平，避免质粒大小/丰度偏差）

T1 IS boundary  : 转座酶/整合酶/relaxase CDS 边界 (1) vs 普通 CDS 边界 (0)
T2 ARG CDS      : 抗性基因 CDS 内部 (1) vs 管家基因 CDS 内部 (0)
T3 ARG boundary : 抗性基因 CDS 边界 (1) vs 管家基因 CDS 边界 (0)
"""
import json, random

ROOT = "/path/to/plasmid_gfm_pilot"
W = 500
CAP = 8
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
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf).upper()
                name, buf = line[1:].strip(), []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf).upper()


def norm_feats(raw):
    out = {}
    for k, v in raw.items():
        acc = k.replace("ref|", "").strip("|")
        fl = []
        for s, e, key, prod in v:
            try:
                s, e = int(s), int(e)
            except Exception:
                continue
            if s > e:
                s, e = e, s
            if key == "gene":
                continue
            fl.append((s, e, key, prod))
        fl.sort()
        out[acc] = fl
    return out


def is_arg(p):
    p = p.lower()
    return any(k in p for k in ARG_KW)


def is_mob(p):
    p = p.lower()
    return any(k in p for k in MOB_KW)


def main():
    feats = norm_feats(json.load(open(f"{ROOT}/data2/features/features2.json")))
    rng = random.Random(0)
    fa = open(f"{ROOT}/data2/tasks.fasta", "w")
    tsv = open(f"{ROOT}/data2/tasks.tsv", "w")
    tsv.write("idx\ttask\tacc\tpos\tlabel\tgc\n")
    idx = 0
    counts = {t: [0, 0] for t in ("T1", "T2", "T3")}
    n_pl = 0

    def add(task, acc, pos, label, seq):
        nonlocal idx
        w = seq[pos - W // 2:pos + W // 2]
        if len(w) < W or w.count("N") > 0.05 * W:
            return
        g = (w.count("G") + w.count("C")) / W
        fa.write(f">{task}|{acc}|{pos}|{label}\n{w}\n")
        tsv.write(f"{idx}\t{task}\t{acc}\t{pos}\t{label}\t{g:.4f}\n")
        idx += 1
        counts[task][label] += 1

    for head, seq in read_fasta(f"{ROOT}/data2/plasmids.fasta"):
        acc = head.split()[0]
        if acc not in feats:
            continue
        L = len(seq)
        fl = [(s, e, k, p) for s, e, k, p in feats[acc]
              if k in ("CDS", "tRNA", "rRNA") and 300 < e - s < 20000]
        if not fl:
            continue
        n_pl += 1

        mob = [(s, e) for s, e, _, p in fl if is_mob(p)]
        arg = [(s, e) for s, e, _, p in fl if is_arg(p) and not is_mob(p)]
        hou = [(s, e) for s, e, _, p in fl if not is_arg(p) and not is_mob(p)]

        def bpts(lst):
            return [p for s, e in lst for p in (s, e) if 1000 <= p <= L - 1000]

        def cpts(lst):
            return [(s + e) // 2 for s, e in lst if 1000 <= (s + e) // 2 <= L - 1000]

        # T1: mobile boundary vs housekeeping boundary
        mp, hp = bpts(mob), bpts(hou)
        rng.shuffle(mp); rng.shuffle(hp)
        k = min(len(mp), len(hp), CAP)
        for p in mp[:k]:
            add("T1", acc, p, 1, seq)
        for p in hp[:k]:
            add("T1", acc, p, 0, seq)

        # T2: ARG CDS center vs housekeeping CDS center
        ac, hc = cpts(arg), cpts(hou)
        rng.shuffle(ac); rng.shuffle(hc)
        k = min(len(ac), len(hc), CAP)
        for p in ac[:k]:
            add("T2", acc, p, 1, seq)
        for p in hc[:k]:
            add("T2", acc, p, 0, seq)

        # T3: ARG CDS boundary vs housekeeping CDS boundary
        ab = bpts(arg)
        rng.shuffle(ab); rng.shuffle(hp)
        k = min(len(ab), len(hp), CAP)
        for p in ab[:k]:
            add("T3", acc, p, 1, seq)
        for p in hp[:k]:
            add("T3", acc, p, 0, seq)

    fa.close(); tsv.close()
    print("plasmids", n_pl, "windows", idx)
    for t, v in counts.items():
        print(t, "neg", v[0], "pos", v[1])


if __name__ == "__main__":
    main()
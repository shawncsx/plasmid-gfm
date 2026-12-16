#!/usr/bin/env python
"""局部定位锐度任务：同一 CDS / 移动元件边界，中心窗口 (1) vs 偏移 250bp 窗口 (0)。

若模型只在"这块区域像边界"上可分、但无法定位到 500bp 精度，则此任务 AUROC 接近 0.5。
"""
import json, random

ROOT = "/path/to/plasmid_gfm_pilot"
W = 500
SHIFT = 250
PER_PL = 10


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
            if key in ("CDS", "tRNA", "rRNA") and 300 < e - s < 20000:
                fl.append((s, e))
        out[acc] = fl
    return out


def main():
    feats = norm_feats(json.load(open(f"{ROOT}/data2/features/features2.json")))
    rng = random.Random(1)
    fa = open(f"{ROOT}/data2/loc.fasta", "w")
    tsv = open(f"{ROOT}/data2/loc.tsv", "w")
    tsv.write("idx\tacc\tpos\tlabel\tgc\n")
    idx = 0
    n_pl = 0
    for head, seq in read_fasta(f"{ROOT}/data2/plasmids.fasta"):
        acc = head.split()[0]
        if acc not in feats or not feats[acc]:
            continue
        L = len(seq)
        sites = [p for s, e in feats[acc] for p in (s, e) if 1500 <= p <= L - 1500]
        if not sites:
            continue
        rng.shuffle(sites)
        n_pl += 1
        for p in sites[:PER_PL]:
            for lab, pos in ((1, p), (0, p + SHIFT)):
                w = seq[pos - W // 2:pos + W // 2]
                if len(w) < W or w.count("N") > 0.05 * W:
                    continue
                g = (w.count("G") + w.count("C")) / W
                fa.write(f">loc|{acc}|{pos}|{lab}\n{w}\n")
                tsv.write(f"{idx}\t{acc}\t{pos}\t{lab}\t{g:.4f}\n")
                idx += 1
    fa.close(); tsv.close()
    print("plasmids", n_pl, "windows", idx)


if __name__ == "__main__":
    main()
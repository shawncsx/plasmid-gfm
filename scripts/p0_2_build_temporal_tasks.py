#!/usr/bin/env python
"""P0-2 step 2: build T1/T2/T3 temporal-holdout windows with the same geometry
as the original tasks (build_tasks.py / build_win2k.py / build_t3w.py).

Usage:
  python p0_2_build_temporal_tasks.py --width 2000 --outdir audit/temporal
  python p0_2_build_temporal_tasks.py --width 500  --outdir audit/temporal

Outputs for width 2000: t1w/t2w/t3w.{fasta,tsv}; width 500: t1/t2/t3.{fasta,tsv}
plus window_counts.tsv and gate.json (eligibility: >=40 test windows of both
labels in a genus; leave-one-genus-out training windows >=300 at 2 kb, >=800 at
500 bp; matching eval_lgout_w.py / eval_lgout.py thresholds).
"""
import argparse
import json
import os
import random
from collections import defaultdict

ROOT = "/path/to/plasmid_gfm_pilot"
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


def norm_feats(raw):
    out = {}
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
        out[acc] = fl
    return out


def is_arg(p):
    p = (p or "").lower()
    return any(k in p for k in ARG_KW) and not any(k in p for k in MOB_KW)


def is_mob(p):
    p = (p or "").lower()
    return any(k in p for k in MOB_KW)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default=f"{ROOT}/audit/temporal")
    ap.add_argument("--features", default="")
    ap.add_argument("--width", type=int, choices=[500, 2000], default=2000)
    ap.add_argument("--cap500", type=int, default=8)
    ap.add_argument("--cap2k", type=int, default=6)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    W = args.width
    cap = args.cap500 if W == 500 else args.cap2k
    prefix = {"T1": "t1" if W == 500 else "t1w", "T2": "t2" if W == 500 else "t2w",
              "T3": "t3" if W == 500 else "t3w"}
    feats_path = args.features or os.path.join(args.outdir, "features.json")
    features = norm_feats(json.load(open(feats_path)))
    meta_path = os.path.join(args.outdir, "meta_plasmids.jsonl")
    acc2genus = {}
    for line in open(meta_path):
        d = json.loads(line)
        hd = d.get("header", "").split()
        acc2genus[d["accession"]] = hd[1] if len(hd) > 1 else "NA"
    print("features", len(features), "meta", len(acc2genus), "width", W, flush=True)

    fa = {t: open(os.path.join(args.outdir, prefix[t] + ".fasta"), "w") for t in ("T1", "T2", "T3")}
    ts = {t: open(os.path.join(args.outdir, prefix[t] + ".tsv"), "w") for t in ("T1", "T2", "T3")}
    for t in ts:
        ts[t].write("idx\tacc\tpos\tlabel\tgc\n")
    idx = {t: 0 for t in ts}
    counts = {t: defaultdict(lambda: [0, 0]) for t in ("T1", "T2", "T3")}  # genus -> [neg,pos]
    rng = random.Random(args.seed)
    n_pl = 0

    for head, seq in read_fasta(os.path.join(args.outdir, "plasmids.fasta")):
        acc = head.split()[0]
        if acc not in features:
            continue
        L = len(seq)
        fl = [(s, e, k, p) for s, e, k, p in features[acc]
              if k in ("CDS", "tRNA", "rRNA") and 300 < e - s < 20000]
        if not fl:
            continue
        n_pl += 1
        genus = acc2genus.get(acc, "NA")
        mob = [(s, e) for s, e, _, p in fl if is_mob(p)]
        arg = [(s, e) for s, e, _, p in fl if is_arg(p)]
        hou = [(s, e) for s, e, _, p in fl if not is_arg(p) and not is_mob(p)]

        if W == 500:
            def bpts(lst):
                return [p for s, e in lst for p in (s, e) if 1000 <= p <= L - 1000]
            def cpts(lst):
                return [(s + e) // 2 for s, e in lst if 1000 <= (s + e) // 2 <= L - 1000]
        else:
            pad = W // 2 + 50
            def bpts(lst):
                return [p for s, e in lst for p in (s, e) if pad < p < L - pad]
            def cpts(lst):
                return [(s + e) // 2 for s, e in lst if pad < (s + e) // 2 < L - pad]

        def emit(task, pos_pts, neg_pts):
            p = list(pos_pts); q = list(neg_pts)
            rng.shuffle(p); rng.shuffle(q)
            k = min(len(p), len(q), cap)
            for lab, pts in ((1, p[:k]), (0, q[:k])):
                for pt in pts:
                    w = seq[pt - W // 2:pt + W // 2]
                    if len(w) < W or w.count("N") > 0.05 * W:
                        continue
                    g = (w.count("G") + w.count("C")) / W
                    fa[task].write(f">{prefix[task]}|{acc}|{pt}|{lab}\n{w}\n")
                    ts[task].write(f"{idx[task]}\t{acc}\t{pt}\t{lab}\t{g:.4f}\n")
                    idx[task] += 1
                    counts[task][genus][lab] += 1

        emit("T1", bpts(mob), bpts(hou))
        emit("T2", cpts(arg), cpts(hou))
        emit("T3", bpts(arg), bpts(hou))

    for t in fa:
        fa[t].close(); ts[t].close()

    min_train = 300 if W == 2000 else 800
    gate = {"width": W, "n_plasmids_with_features": n_pl, "tasks": {}}
    with open(os.path.join(args.outdir, "window_counts.tsv"), "w") as f:
        f.write("task\tgenus\tn_windows\tpos\tneg\teligible\n")
        for t in ("T1", "T2", "T3"):
            tot = sum(a + b for a, b in counts[t].values())
            elig = []
            for g, (neg, pos) in sorted(counts[t].items()):
                n = neg + pos
                ok = (n >= 40 and neg > 0 and pos > 0 and (tot - n) >= min_train)
                if ok:
                    elig.append(g)
                f.write(f"{t}\t{g}\t{n}\t{pos}\t{neg}\t{int(ok)}\n")
            gate["tasks"][t] = {"n_windows": idx[t], "n_genera_total": len(counts[t]),
                                "n_eligible": len(elig), "eligible_genera": elig,
                                "min_test": 40, "min_train": min_train}
            print(t, "windows", idx[t], "genera", len(counts[t]), "eligible", len(elig),
                  elig[:10], flush=True)
    json.dump(gate, open(os.path.join(args.outdir, f"gate_{W}.json"), "w"), indent=1)
    print("saved", os.path.join(args.outdir, f"gate_{W}.json"), flush=True)


if __name__ == "__main__":
    main()
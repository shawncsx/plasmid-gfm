#!/usr/bin/env python
"""2kb 任务上的简单基线：4-mer 频率 + GC，27/7 跨属协议（与 eval_win.py 相同 HOLD）。"""
import json, sys, itertools, os
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score

ROOT = "/path/to/plasmid_gfm_pilot"
HOLD = ["Klebsiella", "Staphylococcus", "Enterococcus", "Levilactobacillus",
        "Acinetobacter", "Escherichia", "Borreliella"]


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


def kmer_mat(seqs, k=4):
    idx = {"".join(p): i for i, p in enumerate(itertools.product("ACGT", repeat=k))}
    X = np.zeros((len(seqs), 4 ** k), dtype=np.float32)
    for r, s in enumerate(seqs):
        n = 0
        for i in range(len(s) - k + 1):
            j = idx.get(s[i:i + k])
            if j is not None:
                X[r, j] += 1
                n += 1
        X[r] /= max(1, n)
    return X


def main():
    t = sys.argv[1]  # t1w / t2w / t3w
    df = pd.read_csv(f"{ROOT}/data2/{t}.tsv", sep="\t")
    seqs = [s for _, s in read_fasta(f"{ROOT}/data2/{t}.fasta")]
    assert len(seqs) == len(df), (len(seqs), len(df))
    cache = f"{ROOT}/results/{t}_4mer.npy"
    if os.path.exists(cache):
        km = np.load(cache)
    else:
        km = kmer_mat(seqs)
        np.save(cache, km)
    acc2g = {}
    for line in open(f"{ROOT}/data2/meta_plasmids.jsonl"):
        d = json.loads(line)
        hd = d.get("header", "").split()
        acc2g[d["accession"]] = hd[1] if len(hd) > 1 else "NA"
    df["genus"] = df.acc.map(acc2g).fillna("NA")
    y = df.label.values
    g = df.genus.values
    gc = (df.gc.values if "gc" in df else np.array([ (s.count("G")+s.count("C"))/max(1,len(s)) for s in seqs])).reshape(-1, 1)
    out = {}
    for name, X in [("4mer", km), ("gc", gc)]:
        tr = ~np.isin(g, HOLD)
        clf = make_pipeline(StandardScaler(), LogisticRegression(max_iter=800, solver="lbfgs"))
        clf.fit(X[tr], y[tr])
        o = {"n": int(len(y)), "train": round(float(roc_auc_score(y[tr], clf.predict_proba(X[tr])[:, 1])), 3)}
        vals = []
        for gn in HOLD:
            m = g == gn
            if m.sum() > 20 and len(np.unique(y[m])) == 2:
                o[gn] = round(float(roc_auc_score(y[m], clf.predict_proba(X[m])[:, 1])), 3)
                vals.append(o[gn])
        o["mean"] = round(float(np.mean(vals)), 3)
        o["min"] = round(float(np.min(vals)), 3)
        out[name] = o
        print(t, name, o, flush=True)
    json.dump(out, open(f"{ROOT}/results/{t}_simple.json", "w"), indent=1)


if __name__ == "__main__":
    main()
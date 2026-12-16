#!/usr/bin/env python
"""匹配 GC + 打乱对照 + 真实表示，一次性出数（liblinear 加速）。"""
import json
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score, average_precision_score

ROOT = "/path/to/plasmid_gfm_pilot"


def kmer4(seqs):
    F = np.zeros((len(seqs), 256), dtype=np.float32)
    for i, s in enumerate(seqs):
        arr = np.frombuffer(s.encode(), dtype=np.uint8)
        v = np.full(len(arr), 99, np.uint8)
        v[arr == ord("A")] = 0; v[arr == ord("C")] = 1; v[arr == ord("G")] = 2; v[arr == ord("T")] = 3
        if len(v) < 4:
            continue
        code = np.zeros(len(v) - 3, np.int64)
        ok = np.ones(len(v) - 3, bool)
        for j in range(4):
            sl = v[j:len(v) - 3 + j]
            code = code * 4 + sl
            ok &= sl < 4
        np.add.at(F[i], code[ok], 1)
        F[i] /= max(1, F[i].sum())
    return F


def cv(X, y, groups):
    oof = np.zeros(len(y))
    for tr, te in GroupKFold(n_splits=5).split(X, y, groups):
        sc = StandardScaler().fit(X[tr])
        clf = LogisticRegression(solver="liblinear", dual=True, C=1.0,
                                 class_weight="balanced", max_iter=1000)
        clf.fit(sc.transform(X[tr]), y[tr])
        oof[te] = clf.predict_proba(sc.transform(X[te]))[:, 1]
    return float(roc_auc_score(y, oof)), float(average_precision_score(y, oof))


def main():
    df = pd.read_csv(f"{ROOT}/data/windows.tsv", sep="\t")
    y = (df.label == "plasmid").astype(int).values
    grp = df.group.values
    emb_last = np.load(f"{ROOT}/results/emb_last.npy")
    emb_mid = np.load(f"{ROOT}/results/emb_mid.npy")
    shuf_last = np.load(f"{ROOT}/results/emb_shuf_last.npy")
    shuf_mid = np.load(f"{ROOT}/results/emb_shuf_mid.npy")
    seqs = [l.strip() for l in open(f"{ROOT}/data/windows.fasta") if not l.startswith(">")]

    # GC 匹配子集
    d = df.copy(); d["bin"] = pd.cut(d.gc, np.arange(0.20, 0.81, 0.02))
    keep = []
    for _, g in d.groupby("bin", observed=True):
        n = min((g.label == "plasmid").sum(), (g.label == "chromosome").sum())
        for lab in ("plasmid", "chromosome"):
            sub = g[g.label == lab]
            if len(sub):
                keep.append(sub.sample(min(n, len(sub)), random_state=0))
    m = pd.concat(keep)
    idx = m.index.values

    out = {"matched": {}, "full": {}, "n_matched": int(len(idx))}
    F = kmer4(seqs)
    for name, X in (("last", emb_last), ("mid", emb_mid), ("kmer4", F)):
        a, p = cv(X[idx], y[idx], grp[idx])
        out["matched"][name] = {"auroc": round(a, 4), "auprc": round(p, 4)}
    for name, X in (("last", emb_last), ("mid", emb_mid), ("kmer4", F)):
        a, p = cv(X, y, grp)
        out["full"][name] = {"auroc": round(a, 4), "auprc": round(p, 4)}
    for name, X in (("shuf_last", shuf_last), ("shuf_mid", shuf_mid)):
        a, p = cv(X, y, grp)
        out["full"][name] = {"auroc": round(a, 4), "auprc": round(p, 4)}

    json.dump(out, open(f"{ROOT}/results/probe3_results.json", "w"), indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
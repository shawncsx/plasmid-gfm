#!/usr/bin/env python
"""对照实验：4-mer 组成基线在同一跨属迁移协议下的表现 + 宿主属可解码性。"""
import json, itertools
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.metrics import roc_auc_score, balanced_accuracy_score
from sklearn.model_selection import StratifiedGroupKFold

ROOT = "/path/to/plasmid_gfm_pilot"
K = 4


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
    idx = { "".join(p): i for i, p in enumerate(itertools.product("ACGT", repeat=k)) }
    X = np.zeros((len(seqs), 4 ** k), dtype=np.float32)
    for r, s in enumerate(seqs):
        for i in range(len(s) - k + 1):
            j = idx.get(s[i:i + k])
            if j is not None:
                X[r, j] += 1
        X[r] /= max(1, len(s) - k + 1)
    return X


def main():
    z = np.load(f"{ROOT}/results/task_emb.npz")
    df = pd.read_csv(f"{ROOT}/data2/tasks.tsv", sep="\t")
    heads, seqs = [], []
    for h, s in read_fasta(f"{ROOT}/data2/tasks.fasta"):
        heads.append(h); seqs.append(s)
    assert len(seqs) == len(df)
    gm = kmer_mat(seqs)
    print("4mer", gm.shape, flush=True)

    acc2genus = {}
    for line in open(f"{ROOT}/data2/meta_plasmids.jsonl"):
        d = json.loads(line)
        hd = d.get("header", "").split()
        acc2genus[d["accession"]] = hd[1] if len(hd) > 1 else "NA"
    df["genus"] = df.acc.map(acc2genus)
    top = df.genus.value_counts().head(7).index.tolist()
    gen = top[0]
    out = {"genus": {}, "host": {}}

    for t in ["T1", "T2", "T3"]:
        m = (df.task == t).values
        y = df.label.values[m]
        gn = df.genus.values[m]
        tr = gn == gen
        res = {}
        for name, X in (("L12", z["L12"][m]), ("4mer", gm[m])):
            clf = make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000))
            clf.fit(X[tr], y[tr])
            r = {"in": roc_auc_score(y[tr], clf.predict_proba(X[tr])[:, 1])}
            for g2 in top[1:]:
                te = gn == g2
                if te.sum() >= 60 and len(np.unique(y[te])) == 2:
                    r[g2] = float(roc_auc_score(y[te], clf.predict_proba(X[te])[:, 1]))
            res[name] = r
        out["genus"][t] = res
        print(t, {k: {kk: round(vv, 3) for kk, vv in v.items()} for k, v in res.items()}, flush=True)

    # 宿主属可解码性（7 属子集，按质粒分组）
    sub = df.genus.isin(top).values
    yg = pd.Categorical(df.genus.values[sub]).codes
    gg = df.acc.values[sub]
    for name, X in (("L6", z["L6"][sub]), ("L12", z["L12"][sub]), ("4mer", gm[sub]), ("gc", df.gc.values[sub][:, None])):
        accs = []
        for tr, te in StratifiedGroupKFold(5, shuffle=True, random_state=0).split(X, yg, gg):
            clf = make_pipeline(StandardScaler(), LogisticRegression(max_iter=3000))
            clf.fit(X[tr], yg[tr])
            accs.append(balanced_accuracy_score(yg[te], clf.predict(X[te])))
        out["host"][name] = [float(np.mean(accs)), float(np.std(accs)), int(len(np.unique(yg)))]
        print("host", name, round(out["host"][name][0], 3), flush=True)
    json.dump(out, open(f"{ROOT}/results/ctrl_xfer.json", "w"), indent=1)
    print("saved")


if __name__ == "__main__":
    main()
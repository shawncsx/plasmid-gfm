#!/usr/bin/env python
"""跨属迁移：在样本最多的属上训练，到其他属上测试，衡量复制子/宿主身份偏置。"""
import json
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold

ROOT = "/path/to/plasmid_gfm_pilot"


def main():
    z = np.load(f"{ROOT}/results/task_emb.npz")
    df = pd.read_csv(f"{ROOT}/data2/tasks.tsv", sep="\t")
    acc2host = {}
    for line in open(f"{ROOT}/data2/meta_plasmids.jsonl"):
        d = json.loads(line)
        acc = d["accession"]
        hd = d.get("header", "").split()
        host = " ".join(hd[1:3]) if len(hd) > 2 else ""
        acc2host[acc] = host

    def genus(h):
        parts = str(h).split()
        return parts[0] if parts else "NA"

    df["genus"] = df.acc.map(lambda a: genus(acc2host.get(a, "")))
    print(df.genus.value_counts().head(8).to_dict(), flush=True)
    top = df.genus.value_counts().head(7).index.tolist()
    gen = top[0]
    out = {}
    for t in ["T1", "T2", "T3"]:
        m = (df.task == t).values
        y = df.label.values[m]
        gn = df.genus.values[m]
        X = z["L12"][m]
        tr = gn == gen
        if tr.sum() < 100 or len(np.unique(y[tr])) < 2:
            continue
        clf = make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000))
        clf.fit(X[tr], y[tr])
        res = {}
        skf = StratifiedKFold(5, shuffle=True, random_state=0)
        aucs = []
        for a, b in skf.split(X[tr], y[tr]):
            aucs.append(roc_auc_score(y[tr][b], clf.predict_proba(X[tr][b])[:, 1]))
        res["in_" + gen] = [float(np.mean(aucs)), float(np.std(aucs)), int(tr.sum())]
        for g2 in top[1:]:
            te = gn == g2
            if te.sum() < 60 or len(np.unique(y[te])) < 2:
                continue
            res["->" + g2] = [float(roc_auc_score(y[te], clf.predict_proba(X[te])[:, 1])), 0.0, int(te.sum())]
        out[t] = res
        print(t, {k: round(v[0], 3) for k, v in res.items()}, flush=True)
    json.dump(out, open(f"{ROOT}/results/xfer_genus.json", "w"), indent=1)
    print("saved")


if __name__ == "__main__":
    main()
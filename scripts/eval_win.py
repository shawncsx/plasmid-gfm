#!/usr/bin/env python
"""2kb 版任务的 27/7 跨属评测（通用版）。

用法: eval_win.py <emb.npz> <data2/xxx.tsv> <tag>
输出 results/{tag}_L6/L12.json
"""
import json, sys
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score

ROOT = "/path/to/plasmid_gfm_pilot"
HOLD = ["Klebsiella", "Staphylococcus", "Enterococcus", "Levilactobacillus",
        "Acinetobacter", "Escherichia", "Borreliella"]

emb = sys.argv[1]
tsvf = sys.argv[2]
TAG = sys.argv[3]
z = np.load(emb)
df = pd.read_csv(tsvf, sep="\t")
acc2g = {}
for line in open(f"{ROOT}/data2/meta_plasmids.jsonl"):
    d = json.loads(line)
    hd = d.get("header", "").split()
    acc2g[d["accession"]] = hd[1] if len(hd) > 1 else "NA"
df["genus"] = df.acc.map(acc2g)
y = df.label.values
g = df.genus.values
for name in ["L6", "L12"]:
    if name not in z.files:
        continue
    X = z[name]
    tr = ~np.isin(g, HOLD)
    clf = make_pipeline(StandardScaler(), LogisticRegression(max_iter=800, solver="lbfgs"))
    clf.fit(X[tr], y[tr])
    out = {"n": int(len(y)), "train": round(float(roc_auc_score(y[tr], clf.predict_proba(X[tr])[:, 1])), 3)}
    vals = []
    for gname in HOLD:
        m = g == gname
        if m.sum() > 20 and len(np.unique(y[m])) == 2:
            out[gname] = round(float(roc_auc_score(y[m], clf.predict_proba(X[m])[:, 1])), 3)
            vals.append(out[gname])
    if not vals:
        print(name, "no eval genus", flush=True)
        continue
    out["mean"] = round(float(np.mean(vals)), 3)
    out["min"] = round(float(np.min(vals)), 3)
    print(TAG, name, out, flush=True)
    json.dump(out, open(f"{ROOT}/results/{TAG}_{name}.json", "w"), indent=1)
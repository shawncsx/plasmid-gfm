#!/usr/bin/env python
"""2kb 版 T3 的 27/7 跨属评测（对照 500bp 版的 0.718）。"""
import json, sys
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score

ROOT = "/path/to/plasmid_gfm_pilot"
HOLD = ["Klebsiella", "Staphylococcus", "Enterococcus", "Levilactobacillus",
        "Acinetobacter", "Escherichia", "Borreliella"]

z = np.load(sys.argv[1] if len(sys.argv) > 1 else f"{ROOT}/results/t3w_emb.npz")
TAG = sys.argv[2] if len(sys.argv) > 2 else "base"
df = pd.read_csv(f"{ROOT}/data2/t3w.tsv", sep="\t")
acc2g = {}
for line in open(f"{ROOT}/data2/meta_plasmids.jsonl"):
    d = json.loads(line)
    hd = d.get("header", "").split()
    acc2g[d["accession"]] = hd[1] if len(hd) > 1 else "NA"
df["genus"] = df.acc.map(acc2g)
y = df.label.values
g = df.genus.values
for name in ["L6", "L12"]:
    X = z[name]
    tr = ~np.isin(g, HOLD)
    clf = make_pipeline(StandardScaler(), LogisticRegression(max_iter=800, solver="lbfgs"))
    clf.fit(X[tr], y[tr])
    out = {"train": float(roc_auc_score(y[tr], clf.predict_proba(X[tr])[:, 1]))}
    vals = []
    for gname in HOLD:
        m = g == gname
        if m.sum() > 20 and len(np.unique(y[m])) == 2:
            out[gname] = round(float(roc_auc_score(y[m], clf.predict_proba(X[m])[:, 1])), 3)
            vals.append(out[gname])
    out["mean"] = round(float(np.mean(vals)), 3)
    out["min"] = round(float(np.min(vals)), 3)
    print(name, out, flush=True)
    json.dump(out, open(f"{ROOT}/results/t3w_{name}_{TAG}.json", "w"), indent=1)
#!/usr/bin/env python
"""公平基线：只用 27 个训练属拟合 L12 探针，在同样 7 个留出属上评测。"""
import json, sys
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score

ROOT = "/path/to/plasmid_gfm_pilot"
HOLD = ["Klebsiella", "Staphylococcus", "Enterococcus", "Levilactobacillus",
        "Acinetobacter", "Escherichia", "Borreliella"]

z = np.load(sys.argv[1] if len(sys.argv) > 1 else f"{ROOT}/results/task_emb.npz")
df = pd.read_csv(f"{ROOT}/data2/tasks.tsv", sep="\t")
acc2g = {}
for line in open(f"{ROOT}/data2/meta_plasmids.jsonl"):
    d = json.loads(line)
    hd = d.get("header", "").split()
    acc2g[d["accession"]] = hd[1] if len(hd) > 1 else "NA"
df["genus"] = df.acc.map(acc2g)

out = {}
for t in ["T1", "T2", "T3"]:
    m = (df.task == t).values
    y = df.label.values[m]; g = df.genus.values[m]; X = z["L12"][m]
    tr = ~np.isin(g, HOLD); te = ~tr
    clf = make_pipeline(StandardScaler(), LogisticRegression(max_iter=600, solver="lbfgs"))
    clf.fit(X[tr], y[tr])
    res = {"train_auc": float(roc_auc_score(y[tr], clf.predict_proba(X[tr])[:, 1]))}
    vals = []
    for gname in HOLD:
        mm = g == gname
        if mm.sum() > 20 and len(np.unique(y[mm])) == 2:
            v = float(roc_auc_score(y[mm], clf.predict_proba(X[mm])[:, 1]))
            res[gname] = v; vals.append(v)
    res["_mean"] = float(np.mean(vals)); res["_min"] = float(np.min(vals))
    out[t] = res
    print(t, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in res.items()}, flush=True)
json.dump(out, open(sys.argv[2] if len(sys.argv) > 2 else f"{ROOT}/results/frozen_hold7.json", "w"), indent=1)
print("saved")
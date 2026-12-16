#!/usr/bin/env python
"""三个下游任务的线性探针基线：Genos-m 各层 vs GC 含量。"""
import json
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline

ROOT = "/path/to/plasmid_gfm_pilot"
TASKS = ["T1", "T2", "T3"]


def main():
    z = np.load(f"{ROOT}/results/task_emb.npz")
    df = pd.read_csv(f"{ROOT}/data2/tasks.tsv", sep="\t")
    assert len(df) == len(z["L6"]), (len(df), len(z["L6"]))
    out = {}
    for t in TASKS:
        m = (df.task == t).values
        y = df.label.values[m]
        g = df.acc.values[m]
        res = {}
        for key in ["L4", "L6", "L8", "L10", "L12", "gc"]:
            X = df.gc.values[m][:, None] if key == "gc" else z[key][m]
            aucs = []
            skf = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=0)
            for tr, te in skf.split(X, y, g):
                if len(np.unique(y[tr])) < 2 or len(np.unique(y[te])) < 2:
                    continue
                clf = make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000, C=1.0))
                clf.fit(X[tr], y[tr])
                aucs.append(roc_auc_score(y[te], clf.predict_proba(X[te])[:, 1]))
            res[key] = [float(np.mean(aucs)), float(np.std(aucs)), len(aucs)]
        res["n"] = int(m.sum())
        res["n_pos"] = int(y.sum())
        out[t] = res
        print(t, "n=", res["n"], {k: round(v[0], 3) for k, v in res.items() if isinstance(v, list)}, flush=True)
    json.dump(out, open(f"{ROOT}/results/task_probe.json", "w"), indent=1)
    print("saved task_probe.json")


if __name__ == "__main__":
    main()
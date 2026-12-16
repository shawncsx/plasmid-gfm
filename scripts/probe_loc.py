#!/usr/bin/env python
"""定位锐度探针：边界中心 vs 偏移 250bp。"""
import json
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline

ROOT = "/path/to/plasmid_gfm_pilot"


def main():
    z = np.load(f"{ROOT}/results/loc_emb.npz")
    df = pd.read_csv(f"{ROOT}/data2/loc.tsv", sep="\t")
    y = df.label.values
    g = df.acc.values
    out = {}
    for key in ["L4", "L6", "L8", "L10", "L12", "gc"]:
        X = df.gc.values[:, None] if key == "gc" else z[key]
        aucs = []
        for tr, te in StratifiedGroupKFold(5, shuffle=True, random_state=0).split(X, y, g):
            if len(np.unique(y[tr])) < 2 or len(np.unique(y[te])) < 2:
                continue
            clf = make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000))
            clf.fit(X[tr], y[tr])
            aucs.append(roc_auc_score(y[te], clf.predict_proba(X[te])[:, 1]))
        out[key] = [float(np.mean(aucs)), float(np.std(aucs))]
        print(key, round(out[key][0], 3), flush=True)
    out["n"] = int(len(y))
    json.dump(out, open(f"{ROOT}/results/loc_probe.json", "w"), indent=1)


if __name__ == "__main__":
    main()
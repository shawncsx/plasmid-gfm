#!/usr/bin/env python
"""逐层扫描：每一层在复制子判别上的 AUROC（真实 vs 二核苷酸打乱）。"""
import json
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score

ROOT = "/path/to/plasmid_gfm_pilot"


def cv(X, y, groups):
    oof = np.zeros(len(y))
    for tr, te in GroupKFold(n_splits=5).split(X, y, groups):
        sc = StandardScaler().fit(X[tr])
        clf = LogisticRegression(max_iter=300, solver="lbfgs", class_weight="balanced")
        clf.fit(sc.transform(X[tr]), y[tr])
        oof[te] = clf.predict_proba(sc.transform(X[te]))[:, 1]
    return float(roc_auc_score(y, oof))


def main():
    df = pd.read_csv(f"{ROOT}/data/windows.tsv", sep="\t")
    y = (df.label == "plasmid").astype(int).values
    g = df.group.values
    real = np.load(f"{ROOT}/results/layers_real.npz")
    shuf = np.load(f"{ROOT}/results/layers_shuf.npz")
    out = {}
    for l in range(1, 13):
        k = f"L{l}"
        out[k] = {"real": round(cv(real[k], y, g), 4), "shuf": round(cv(shuf[k], y, g), 4)}
        print(k, out[k], flush=True)
    json.dump(out, open(f"{ROOT}/results/layer_sweep.json", "w"), indent=2)


if __name__ == "__main__":
    main()
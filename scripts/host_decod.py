#!/usr/bin/env python
"""宿主属可解码性（任意 npz 表示）：7 个最大属，按质粒分组 5 折，平衡准确率。

用法: host_decod.py <emb.npz> <out.json>
"""
import json, sys
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.metrics import balanced_accuracy_score

ROOT = "/path/to/plasmid_gfm_pilot"


def main():
    emb = sys.argv[1] if len(sys.argv) > 1 else f"{ROOT}/results/task_emb.npz"
    out_path = sys.argv[2] if len(sys.argv) > 2 else f"{ROOT}/results/host_decod.json"
    z = np.load(emb)
    df = pd.read_csv(f"{ROOT}/data2/tasks.tsv", sep="\t")
    acc2genus = {}
    for line in open(f"{ROOT}/data2/meta_plasmids.jsonl"):
        d = json.loads(line)
        hd = d.get("header", "").split()
        acc2genus[d["accession"]] = hd[1] if len(hd) > 1 else "NA"
    df["genus"] = df.acc.map(acc2genus)
    top = df.genus.value_counts().head(7).index.tolist()
    sub = df.genus.isin(top).values
    yg = pd.Categorical(df.genus.values[sub]).codes
    gg = df.acc.values[sub]
    out = {}
    for name in ["L12"] + (["L6"] if "L6" in z else []):
        X = z[name][sub]
        accs = []
        for tr, te in StratifiedGroupKFold(5, shuffle=True, random_state=0).split(X, yg, gg):
            clf = make_pipeline(StandardScaler(), LogisticRegression(max_iter=600, solver="lbfgs"))
            clf.fit(X[tr], yg[tr])
            accs.append(balanced_accuracy_score(yg[te], clf.predict(X[te])))
        out[name] = [float(np.mean(accs)), float(np.std(accs)), int(len(np.unique(yg)))]
        print(name, round(out[name][0], 3), flush=True)
    json.dump(out, open(out_path, "w"), indent=1)
    print("saved", out_path)


if __name__ == "__main__":
    main()
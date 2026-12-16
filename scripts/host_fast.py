#!/usr/bin/env python
"""快速版宿主属可解码性（SGD 线性分类器 + 128 维 PCA），避免多分类 lbfgs 卡住。"""
import json
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.linear_model import SGDClassifier
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.metrics import balanced_accuracy_score

ROOT = "/path/to/plasmid_gfm_pilot"


def main():
    z = np.load(f"{ROOT}/results/task_emb.npz")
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
    for name in ["gc", "L6", "L12"]:
        X = df.gc.values[sub][:, None] if name == "gc" else z[name][sub]
        accs = []
        for tr, te in StratifiedGroupKFold(5, shuffle=True, random_state=0).split(X, yg, gg):
            steps = [StandardScaler()]
            if X.shape[1] > 128:
                steps.append(PCA(n_components=128, random_state=0))
            steps.append(SGDClassifier(loss="log_loss", alpha=1e-3, max_iter=3000, tol=1e-4, random_state=0))
            clf = make_pipeline(*steps)
            clf.fit(X[tr], yg[tr])
            accs.append(balanced_accuracy_score(yg[te], clf.predict(X[te])))
        out[name] = [float(np.mean(accs)), float(np.std(accs)), int(len(np.unique(yg)))]
        print("host", name, round(out[name][0], 3), "+-", round(out[name][1], 3), flush=True)
    json.dump(out, open(f"{ROOT}/results/host_fast.json", "w"), indent=1)
    print("saved")


if __name__ == "__main__":
    main()
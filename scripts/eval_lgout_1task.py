#!/usr/bin/env python
"""500bp leave-genus-out 单任务并行版（只算 L6/L12，口径与 eval_lgout.py 相同）。

用法: eval_lgout_1task.py <emb.npz> <T1|T2|T3> <out.json>
"""
import json, sys
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score, balanced_accuracy_score

ROOT = "/path/to/plasmid_gfm_pilot"
MIN_TEST, MIN_TRAIN = 40, 800


def main():
    emb, task, out_path = sys.argv[1], sys.argv[2], sys.argv[3]
    z = np.load(emb)
    df = pd.read_csv(f"{ROOT}/data2/tasks.tsv", sep="\t")
    acc2genus = {}
    for line in open(f"{ROOT}/data2/meta_plasmids.jsonl"):
        d = json.loads(line)
        hd = d.get("header", "").split()
        acc2genus[d["accession"]] = hd[1] if len(hd) > 1 else "NA"
    df["genus"] = df.acc.map(acc2genus).fillna("NA")
    m = (df.task == task).values
    y = df.label.values[m]
    gn = df.genus.values[m]
    feats = {"L6": z["L6"][m], "L12": z["L12"][m]}
    res = {}
    for g in pd.Series(gn).value_counts().index:
        te = gn == g
        tr = ~te
        if te.sum() < MIN_TEST or tr.sum() < MIN_TRAIN:
            continue
        if len(np.unique(y[te])) < 2 or len(np.unique(y[tr])) < 2:
            continue
        res[g] = {"n_test": int(te.sum())}
        for name, X in feats.items():
            clf = make_pipeline(StandardScaler(), LogisticRegression(max_iter=600, solver="lbfgs"))
            clf.fit(X[tr], y[tr])
            p = clf.predict_proba(X[te])[:, 1]
            res[g][name] = [float(roc_auc_score(y[te], p)),
                            float(balanced_accuracy_score(y[te], (p > 0.5).astype(int)))]
        print(task, g, round(res[g]["L12"][0], 3), flush=True)
    keys = list(res)
    summary = {}
    for name in feats:
        vals = [res[g][name][0] for g in keys]
        summary[name] = [float(np.mean(vals)), float(np.std(vals)), float(np.min(vals)),
                         min(keys, key=lambda g: res[g][name][0]) if keys else None]
    json.dump({"task": task, "per_genus": res, "summary": summary, "n_genera": len(keys)},
              open(out_path, "w"), indent=1)
    print("saved", out_path, task, "genera", len(keys),
          "L12 mean %.3f min %.3f (%s)" % (summary["L12"][0], summary["L12"][2], summary["L12"][3]),
          flush=True)


if __name__ == "__main__":
    main()
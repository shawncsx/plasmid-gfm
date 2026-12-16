#!/usr/bin/env python
"""2kb 版的 leave-one-genus-out 评测（34 个宿主属逐一留出）。

用法: eval_lgout_w.py <emb.npz> <data2/xxx.tsv> <tag> [L12]
结果写到 results/lgout_{tag}.json
"""
import json, sys
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score

ROOT = "/path/to/plasmid_gfm_pilot"
MIN_TEST, MIN_TRAIN = 40, 300   # 2kb 窗口少，训练集门槛相应降低


def main():
    emb, tsvf, tag = sys.argv[1], sys.argv[2], sys.argv[3]
    layer = sys.argv[4] if len(sys.argv) > 4 else "L12"
    z = np.load(emb)
    X = z[layer]
    df = pd.read_csv(tsvf, sep="\t")
    acc2g = {}
    for line in open(f"{ROOT}/data2/meta_plasmids.jsonl"):
        d = json.loads(line)
        hd = d.get("header", "").split()
        acc2g[d["accession"]] = hd[1] if len(hd) > 1 else "NA"
    df["genus"] = df.acc.map(acc2g).fillna("NA")
    y = df.label.values
    g = df.genus.values

    res = {}
    for gn in pd.Series(g).value_counts().index:
        te = g == gn
        tr = ~te
        if te.sum() < MIN_TEST or tr.sum() < MIN_TRAIN:
            continue
        if len(np.unique(y[te])) < 2 or len(np.unique(y[tr])) < 2:
            continue
        clf = make_pipeline(StandardScaler(), LogisticRegression(max_iter=600, solver="lbfgs"))
        clf.fit(X[tr], y[tr])
        res[gn] = {"n_test": int(te.sum()),
                   "auc": float(roc_auc_score(y[te], clf.predict_proba(X[te])[:, 1]))}

    keys = list(res)
    vals = [res[k]["auc"] for k in keys]
    worst = min(keys, key=lambda k: res[k]["auc"])
    out = {"tag": tag, "layer": layer, "n_genera": len(keys),
           "per_genus": res,
           "summary": {"mean": float(np.mean(vals)), "std": float(np.std(vals)),
                       "min": float(np.min(vals)), "worst": worst}}
    print(tag, layer, "genera", len(keys), "mean %.3f +- %.3f  min %.3f (%s)" %
          (out["summary"]["mean"], out["summary"]["std"], out["summary"]["min"], worst), flush=True)
    json.dump(out, open(f"{ROOT}/results/lgout_{tag}.json", "w"), indent=1)
    print("saved", f"lgout_{tag}.json", flush=True)


if __name__ == "__main__":
    main()
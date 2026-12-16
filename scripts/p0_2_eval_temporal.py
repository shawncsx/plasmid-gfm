#!/usr/bin/env python
"""P0-2 step 4: leave-one-genus-out evaluation on temporal-holdout tasks.

Same probe protocol as eval_lgout_w.py (StandardScaler + LogisticRegression
lbfgs, max_iter 600; >=40 test windows and >=300 training windows by default).
Genera come from the temporal meta_plasmids.jsonl, not data2.

Usage:
  python p0_2_eval_temporal.py <emb.npz> <t1w.tsv> <tag> [layer] [meta.jsonl] [min_train]
Output: results/temporal_{tag}.json
"""
import json
import os
import sys

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ROOT = "/path/to/plasmid_gfm_pilot"


def main():
    emb, tsvf, tag = sys.argv[1], sys.argv[2], sys.argv[3]
    layer = sys.argv[4] if len(sys.argv) > 4 else "L12"
    meta = sys.argv[5] if len(sys.argv) > 5 else f"{ROOT}/audit/temporal/meta_plasmids.jsonl"
    min_train = int(sys.argv[6]) if len(sys.argv) > 6 else 300
    z = np.load(emb)
    if layer not in z.files:
        raise SystemExit(f"{layer} not in {emb}: {z.files}")
    X = z[layer]
    df = pd.read_csv(tsvf, sep="\t")
    acc2g = {}
    for line in open(meta):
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
        if te.sum() < 40 or tr.sum() < min_train:
            continue
        if len(np.unique(y[te])) < 2 or len(np.unique(y[tr])) < 2:
            continue
        clf = make_pipeline(StandardScaler(), LogisticRegression(max_iter=600, solver="lbfgs"))
        clf.fit(X[tr], y[tr])
        res[gn] = {"n_test": int(te.sum()),
                   "auc": float(roc_auc_score(y[te], clf.predict_proba(X[te])[:, 1]))}
    keys = list(res)
    out = {"tag": tag, "tsv": tsvf, "emb": emb, "layer": layer,
           "min_train": min_train, "n_genera": len(keys), "per_genus": res}
    if keys:
        vals = [res[k]["auc"] for k in keys]
        worst = min(keys, key=lambda k: res[k]["auc"])
        out["summary"] = {"mean": float(np.mean(vals)), "std": float(np.std(vals)),
                          "min": float(np.min(vals)), "worst": worst}
        print(tag, layer, "genera", len(keys), "mean %.3f +- %.3f min %.3f (%s)" %
              (out["summary"]["mean"], out["summary"]["std"], out["summary"]["min"], worst), flush=True)
    else:
        out["summary"] = None
        print(tag, "no eligible genus", flush=True)
    os.makedirs(f"{ROOT}/results", exist_ok=True)
    path = f"{ROOT}/results/temporal_{tag}.json"
    json.dump(out, open(path, "w"), indent=1)
    print("saved", path, flush=True)


if __name__ == "__main__":
    main()
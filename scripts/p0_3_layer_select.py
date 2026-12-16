#!/usr/bin/env python
"""P0-3 / P1-4: honest layer selection for baseline embeddings.

Fixes the protocol issue that the old eval_bench.py picked the best layer using
the 7 holdout genera. Here the layer is chosen by genus-grouped cross-validation
*inside the 27 training genera* (5 folds), then the probe is fit on all 27
training genera and evaluated once on the 7 holdout genera. Also reports a fixed
L12 readout and, for transparency only, the legacy best-on-holdout layer.

Usage:
  python p0_3_layer_select.py <emb.npz> <data2/t1w.tsv> <tag> [--out results/layer_select_tag.json]
"""
import argparse
import json
import os

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ROOT = "/path/to/plasmid_gfm_pilot"
HOLD = ["Klebsiella", "Staphylococcus", "Enterococcus", "Levilactobacillus",
        "Acinetobacter", "Escherichia", "Borreliella"]


def clf():
    return make_pipeline(StandardScaler(), LogisticRegression(max_iter=600, solver="lbfgs"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("emb")
    ap.add_argument("tsv")
    ap.add_argument("tag")
    ap.add_argument("--out", default="")
    ap.add_argument("--meta", default=f"{ROOT}/data2/meta_plasmids.jsonl")
    ap.add_argument("--folds", type=int, default=5)
    args = ap.parse_args()
    z = np.load(args.emb)
    layers = sorted(z.files, key=lambda k: int(k[1:]))
    df = pd.read_csv(args.tsv, sep="\t")
    acc2g = {}
    for line in open(args.meta):
        d = json.loads(line)
        hd = d.get("header", "").split()
        acc2g[d["accession"]] = hd[1] if len(hd) > 1 else "NA"
    df["genus"] = df.acc.map(acc2g).fillna("NA")
    y = df.label.values
    g = df.genus.values
    train_g = sorted(set(g) - set(HOLD))
    hold_mask = np.isin(g, HOLD)
    train_mask = ~hold_mask
    # deterministic genus folds inside the 27 training genera
    folds = {gn: i % args.folds for i, gn in enumerate(train_g)}
    out = {"tag": args.tag, "tsv": args.tsv, "emb": args.emb,
           "layers": layers, "n_train_genera": len(train_g), "n_holdout_genera": len(HOLD),
           "layer_selection": {}, "fixed_L12": {}, "legacy_best_on_holdout": {}}

    for l in layers:
        X = z[l]
        # validation inside training genera
        val_aucs = []
        for f in range(args.folds):
            val = np.isin(g, [gn for gn in train_g if folds[gn] == f])
            tr = train_mask & ~val
            if val.sum() == 0 or len(np.unique(y[val])) < 2 or len(np.unique(y[tr])) < 2:
                continue
            c = clf().fit(X[tr], y[tr])
            val_aucs.append(float(roc_auc_score(y[val], c.predict_proba(X[val])[:, 1])))
        # fit on all 27, evaluate 7 holdout
        c = clf().fit(X[train_mask], y[train_mask])
        per = {}
        for gn in HOLD:
            m = g == gn
            if m.sum() > 20 and len(np.unique(y[m])) == 2:
                per[gn] = float(roc_auc_score(y[m], c.predict_proba(X[m])[:, 1]))
        vals = list(per.values())
        out["layer_selection"][l] = {
            "val_auroc_mean": float(np.mean(val_aucs)) if val_aucs else None,
            "holdout_mean": float(np.mean(vals)) if vals else None,
            "holdout_min": float(np.min(vals)) if vals else None,
            "holdout_per_genus": per,
        }

    best_val = max(layers, key=lambda l: (out["layer_selection"][l]["val_auroc_mean"] is not None,
                                           out["layer_selection"][l]["val_auroc_mean"] or -1))
    best_legacy = max(layers, key=lambda l: out["layer_selection"][l]["holdout_mean"] or -1)
    out["selected_by_validation"] = {
        "layer": best_val,
        "holdout_mean": out["layer_selection"][best_val]["holdout_mean"],
        "holdout_min": out["layer_selection"][best_val]["holdout_min"],
        "holdout_per_genus": out["layer_selection"][best_val]["holdout_per_genus"],
    }
    if "L12" in layers:
        out["fixed_L12"] = out["layer_selection"]["L12"]
    out["legacy_best_on_holdout"] = {
        "layer": best_legacy,
        "holdout_mean": out["layer_selection"][best_legacy]["holdout_mean"],
        "holdout_min": out["layer_selection"][best_legacy]["holdout_min"],
        "note": "reported only for transparency; do NOT use for headline numbers",
    }
    out_path = args.out or f"{ROOT}/results/layer_select_{args.tag}.json"
    json.dump(out, open(out_path, "w"), indent=1)
    print(args.tag, "selected", best_val,
          "val %.3f holdout %.3f / %.3f" %
          (out["layer_selection"][best_val]["val_auroc_mean"] or -1,
           out["selected_by_validation"]["holdout_mean"] or -1,
           out["selected_by_validation"]["holdout_min"] or -1),
          "legacy", best_legacy, "L12",
          (out["fixed_L12"].get("holdout_mean") if out["fixed_L12"] else None),
          flush=True)
    print("saved", out_path, flush=True)


if __name__ == "__main__":
    main()
#!/usr/bin/env python
"""P0-2 temporal-holdout evaluator (fast exact-objective L2 logistic probe).

The main-protocol probe is StandardScaler + LogisticRegression(lbfgs, C=1,
max_iter=600). On the temporal tasks each leave-one-genus-out fold trains on
~40k x 1024 windows, so the sklearn LBFGS probe takes minutes per fold. Here we
minimise the identical objective

    mean_i BCEWithLogits(w.x_i + b, y_i) + ||w||^2 / (2 C n)

with torch LBFGS (strong Wolfe line search) after the same StandardScaler
statistics on the training fold. This is the same L2 logistic regression
problem and is used identically for every model/task compared on temporal
data. CPU torch with 16 threads; one fold at a time, progress printed.

Usage:
  python p0_2_eval_temporal_torch.py <emb.npz> <tsv> <tag> [layer] [meta] [min_train] [threads]
Output: results/temporal_{tag}.json
"""
import json
import os
import sys
import time

import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F
from sklearn.metrics import roc_auc_score

ROOT = "/path/to/plasmid_gfm_pilot"


def fit_auc(Xtr, ytr, Xte, yte, threads=16, max_iter=100):
    torch.set_num_threads(threads)
    mu = Xtr.mean(0)
    sd = Xtr.std(0).clip(min=1e-4)
    Xtr = torch.from_numpy(((Xtr - mu) / sd).astype(np.float32))
    Xte = torch.from_numpy(((Xte - mu) / sd).astype(np.float32))
    ytr = torch.from_numpy(ytr.astype(np.float32))
    n = float(len(ytr))
    C = 1.0
    w = torch.zeros(Xtr.shape[1], dtype=torch.float32, requires_grad=True)
    b = torch.zeros(1, dtype=torch.float32, requires_grad=True)
    opt = torch.optim.LBFGS([w, b], lr=1.0, max_iter=max_iter, tolerance_grad=1e-6,
                            tolerance_change=1e-9, history_size=20,
                            line_search_fn="strong_wolfe")

    def closure():
        opt.zero_grad()
        logits = Xtr @ w + b
        loss = F.binary_cross_entropy_with_logits(logits, ytr) + (w * w).sum() / (2.0 * C * n)
        loss.backward()
        return loss

    opt.step(closure)
    with torch.no_grad():
        scores = (Xte @ w + b).numpy()
    return float(roc_auc_score(yte, scores))


def main():
    emb, tsvf, tag = sys.argv[1], sys.argv[2], sys.argv[3]
    layer = sys.argv[4] if len(sys.argv) > 4 else "L12"
    meta = sys.argv[5] if len(sys.argv) > 5 else f"{ROOT}/audit/temporal/meta_plasmids.jsonl"
    min_train = int(sys.argv[6]) if len(sys.argv) > 6 else 300
    threads = int(sys.argv[7]) if len(sys.argv) > 7 else 16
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
    genera = list(pd.Series(g).value_counts().index)
    print(tag, layer, "windows", len(df), "genera", len(genera), "threads", threads, flush=True)
    t0 = time.time()
    res = {}
    for gn in genera:
        te = g == gn
        tr = ~te
        if te.sum() < 40 or tr.sum() < min_train:
            continue
        if len(np.unique(y[te])) < 2 or len(np.unique(y[tr])) < 2:
            continue
        t1 = time.time()
        auc = fit_auc(X[tr], y[tr], X[te], y[te], threads=threads)
        res[gn] = {"n_test": int(te.sum()), "auc": auc}
        if len(res) % 10 == 0:
            print(f"  {len(res)} folds {time.time()-t0:.0f}s (last {gn} {time.time()-t1:.1f}s)", flush=True)
    keys = list(res)
    out = {"tag": tag, "tsv": tsvf, "emb": emb, "layer": layer,
           "min_train": min_train, "n_genera": len(keys), "per_genus": res,
           "probe": "StandardScaler + L2 logistic (C=1), torch LBFGS max_iter=100, strong_wolfe; same objective as sklearn lbfgs probe"}
    if keys:
        vals = [res[k]["auc"] for k in keys]
        worst = min(keys, key=lambda k: res[k]["auc"])
        out["summary"] = {"mean": float(np.mean(vals)), "std": float(np.std(vals)),
                          "min": float(np.min(vals)), "worst": worst}
        print(tag, layer, "genera", len(keys), "mean %.3f +- %.3f min %.3f (%s) %.0fs" %
              (out["summary"]["mean"], out["summary"]["std"], out["summary"]["min"], worst,
               time.time() - t0), flush=True)
    else:
        out["summary"] = None
        print(tag, "no eligible genus", flush=True)
    os.makedirs(f"{ROOT}/results", exist_ok=True)
    path = f"{ROOT}/results/temporal_{tag}.json"
    json.dump(out, open(path, "w"), indent=1)
    print("saved", path, flush=True)


if __name__ == "__main__":
    main()
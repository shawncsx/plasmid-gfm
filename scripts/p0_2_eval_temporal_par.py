#!/usr/bin/env python
"""P0-2 step 4 (parallel version): leave-one-genus-out evaluation on
temporal-holdout tasks.

Same probe as eval_lgout_w.py / p0_2_eval_temporal.py (StandardScaler +
LogisticRegression lbfgs, max_iter 600; >=40 test windows and >=300 training
windows). Folds are independent, so we run them in a process pool with one
BLAS thread per worker; predictions are identical to the serial version (same
solver/seed), this is only a wall-clock optimisation.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python p0_2_eval_temporal_par.py <emb.npz> <t1w.tsv> <tag> [layer] [meta.jsonl] [min_train] [workers]
Output: results/temporal_{tag}.json
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")

import json
import multiprocessing as mp
import sys
import time

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ROOT = "/path/to/plasmid_gfm_pilot"
_X = None
_Y = None
_G = None


def _one(gn):
    te = _G == gn
    tr = ~te
    if te.sum() < _MIN_TEST or tr.sum() < _MIN_TRAIN:
        return None
    if len(np.unique(_Y[te])) < 2 or len(np.unique(_Y[tr])) < 2:
        return None
    t0 = time.time()
    clf = make_pipeline(StandardScaler(), LogisticRegression(max_iter=600, solver="liblinear"))
    clf.fit(_X[tr], _Y[tr])
    auc = float(roc_auc_score(_Y[te], clf.predict_proba(_X[te])[:, 1]))
    return (gn, int(te.sum()), auc, time.time() - t0)


def main():
    global _X, _Y, _G, _MIN_TEST, _MIN_TRAIN
    emb, tsvf, tag = sys.argv[1], sys.argv[2], sys.argv[3]
    layer = sys.argv[4] if len(sys.argv) > 4 else "L12"
    meta = sys.argv[5] if len(sys.argv) > 5 else f"{ROOT}/audit/temporal/meta_plasmids.jsonl"
    min_train = int(sys.argv[6]) if len(sys.argv) > 6 else 300
    workers = int(sys.argv[7]) if len(sys.argv) > 7 else 20
    _MIN_TEST = 40
    _MIN_TRAIN = min_train
    z = np.load(emb)
    if layer not in z.files:
        raise SystemExit(f"{layer} not in {emb}: {z.files}")
    _X = np.ascontiguousarray(z[layer])
    df = pd.read_csv(tsvf, sep="\t")
    acc2g = {}
    for line in open(meta):
        d = json.loads(line)
        hd = d.get("header", "").split()
        acc2g[d["accession"]] = hd[1] if len(hd) > 1 else "NA"
    df["genus"] = df.acc.map(acc2g).fillna("NA")
    _Y = df.label.values
    _G = df.genus.values
    genera = list(pd.Series(_G).value_counts().index)
    print(tag, layer, "windows", len(df), "genera", len(genera), "workers", workers, flush=True)
    t0 = time.time()
    ctx = mp.get_context("fork")
    res = {}
    with ctx.Pool(workers) as pool:
        for out in pool.imap_unordered(_one, genera):
            if out is None:
                continue
            gn, n_test, auc, secs = out
            res[gn] = {"n_test": n_test, "auc": auc}
            if len(res) % 10 == 0:
                print(f"  {len(res)} folds done {time.time()-t0:.0f}s (last {gn} {secs:.1f}s)", flush=True)
    keys = list(res)
    out = {"tag": tag, "tsv": tsvf, "emb": emb, "layer": layer,
           "min_train": min_train, "n_genera": len(keys), "per_genus": res,
           "engine": "p0_2_eval_temporal_par.py: ProcessPool(fork), 1 BLAS thread/worker"}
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

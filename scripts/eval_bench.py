#!/usr/bin/env python
"""在对照基座嵌入上跑我们自己的两套协议。

用法: eval_bench.py <emb.npz> <tag> [hold7|lgout|both]
 hold7: 27 训练属 -> 7 留出属，扫所有层
 lgout: 34 属逐一留出，只跑 L6/L12
"""
import json, sys
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score

ROOT = "/path/to/plasmid_gfm_pilot"
HOLD = ["Klebsiella", "Staphylococcus", "Enterococcus", "Levilactobacillus",
        "Acinetobacter", "Escherichia", "Borreliella"]
MIN_TEST, MIN_TRAIN = 40, 800


def clf():
    return make_pipeline(StandardScaler(), LogisticRegression(max_iter=600, solver="lbfgs"))


def main():
    emb, tag = sys.argv[1], sys.argv[2]
    mode = sys.argv[3] if len(sys.argv) > 3 else "both"
    z = np.load(emb)
    layers = sorted(z.files, key=lambda k: int(k[1:]))
    df = pd.read_csv(f"{ROOT}/data2/tasks.tsv", sep="\t")
    acc2g = {}
    for line in open(f"{ROOT}/data2/meta_plasmids.jsonl"):
        d = json.loads(line)
        hd = d.get("header", "").split()
        acc2g[d["accession"]] = hd[1] if len(hd) > 1 else "NA"
    df["genus"] = df.acc.map(acc2g).fillna("NA")
    print(tag, "layers", layers, flush=True)

    out = {"tag": tag, "layers": layers}

    if mode in ("hold7", "both"):
        h7 = {}
        for t in ["T1", "T2", "T3"]:
            m = (df.task == t).values
            y = df.label.values[m]
            g = df.genus.values[m]
            tr, te = ~np.isin(g, HOLD), np.isin(g, HOLD)
            h7[t] = {}
            for l in layers:
                X = z[l][m]
                c = clf().fit(X[tr], y[tr])
                vals = {}
                for gn in HOLD:
                    mm = g == gn
                    if mm.sum() > 20 and len(np.unique(y[mm])) == 2:
                        vals[gn] = float(roc_auc_score(y[mm], c.predict_proba(X[mm])[:, 1]))
                h7[t][l] = {"mean": float(np.mean(list(vals.values()))),
                            "min": float(np.min(list(vals.values()))),
                            "train_auc": float(roc_auc_score(y[tr], c.predict_proba(X[tr])[:, 1])),
                            "per_genus": vals}
            best = max(layers, key=lambda l: h7[t][l]["mean"])
            print(f"  {t} hold7 best={best} mean={h7[t][best]['mean']:.3f} min={h7[t][best]['min']:.3f} "
                  f"| L12 {h7[t].get('L12', {}).get('mean', float('nan')):.3f}", flush=True)
        out["hold7"] = h7

    if mode in ("lgout", "both"):
        lg = {}
        use = [l for l in ("L6", "L12") if l in layers]
        for t in ["T1", "T2", "T3"]:
            m = (df.task == t).values
            y = df.label.values[m]
            g = df.genus.values[m]
            res = {}
            for gn in pd.Series(g).value_counts().index:
                te = g == gn
                tr = ~te
                if te.sum() < MIN_TEST or tr.sum() < MIN_TRAIN:
                    continue
                if len(np.unique(y[te])) < 2 or len(np.unique(y[tr])) < 2:
                    continue
                res[gn] = {}
                for l in use:
                    X = z[l][m]
                    c = clf().fit(X[tr], y[tr])
                    res[gn][l] = float(roc_auc_score(y[te], c.predict_proba(X[te])[:, 1]))
            summ = {}
            for l in use:
                v = [res[gn][l] for gn in res]
                summ[l] = [float(np.mean(v)), float(np.min(v))]
            lg[t] = {"per_genus": res, "summary": summ, "n_genera": len(res)}
            print("  ", t, {l: [round(summ[l][0], 3), round(summ[l][1], 3)] for l in use}, flush=True)
        out["lgout"] = lg

    path = f"{ROOT}/results/bench_{tag}.json"
    json.dump(out, open(path, "w"), indent=1)
    print("saved", path, flush=True)


if __name__ == "__main__":
    main()
#!/usr/bin/env python
"""同宿主配对对照：只比较同一物种内部的质粒窗口与染色体窗口。"""
import json
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.metrics import roc_auc_score

ROOT = "/path/to/plasmid_gfm_pilot"


def cv(X, y, groups):
    y = np.asarray(y).astype(int).ravel()
    groups = np.asarray(groups)
    if X.shape[0] != y.shape[0]:
        raise ValueError(f"shape mismatch X={X.shape} y={y.shape}")
    oof = np.zeros(len(y))
    k = int(min(5, len(set(groups))))
    folds = StratifiedGroupKFold(n_splits=k, shuffle=True, random_state=0)
    for tr, te in folds.split(X, y, groups):
        if len(set(y[tr])) < 2:
            continue
        sc = StandardScaler().fit(X[tr])
        clf = LogisticRegression(solver="liblinear", dual=True, class_weight="balanced", max_iter=1000)
        clf.fit(sc.transform(X[tr]), y[tr])
        oof[te] = clf.predict_proba(sc.transform(X[te]))[:, 1]
    return float(roc_auc_score(y, oof))


def main():
    df = pd.read_csv(f"{ROOT}/data2/windows.tsv", sep="\t")
    emb = {"L6": np.load(f"{ROOT}/results/emb2_mid.npy"),
           "L12": np.load(f"{ROOT}/results/emb2_last.npy")}
    assert len(df) == len(emb["L6"])
    y = (df.label == "plasmid").astype(int).values

    pl_hosts = set(df[df.label == "plasmid"].host)
    ch_hosts = set(df[df.label == "chromosome"].host)
    common = sorted(pl_hosts & ch_hosts)
    rows = []
    for h in common:
        m = (df.host == h).values
        if (y[m] == 1).sum() < 60 or (y[m] == 0).sum() < 20:
            continue
        rec = {"host": h, "n_pl": int((y[m] == 1).sum()), "n_ch": int((y[m] == 0).sum())}
        for k, X in emb.items():
            rec[k] = round(cv(X[m], y[m], df.group.values[m]), 4)
        rows.append(rec)
    out = {"n_common_hosts": len(common), "n_used": len(rows), "rows": rows}
    if rows:
        for k in ("L6", "L12"):
            out[f"macro_{k}"] = round(float(np.mean([r[k] for r in rows])), 4)
        # 宿主等权的池化 AUROC：每个宿主内部的 OOF 分数拼接后再算（近似）
    # 全量对照（含所有宿主）
    for k, X in emb.items():
        out[f"pooled_{k}"] = round(cv(X, y, df.group.values), 4)
    json.dump(out, open(f"{ROOT}/results/host_matched.json", "w"), indent=2)
    print(json.dumps({k: v for k, v in out.items() if k != "rows"}, indent=2, ensure_ascii=False))
    for r in sorted(rows, key=lambda r: -r["L6"])[:15]:
        print(f"{r['host'][:32]:34s} pl={r['n_pl']:5d} ch={r['n_ch']:4d}  L6={r['L6']:.3f}  L12={r['L12']:.3f}")


if __name__ == "__main__":
    main()
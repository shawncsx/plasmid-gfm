#!/usr/bin/env python
"""补充分析：留一基因组验证 + 中间层 + 打乱对照。"""
import json, os
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score, average_precision_score

ROOT = "/path/to/plasmid_gfm_pilot"


def load_seqs():
    seqs = []
    with open(f"{ROOT}/data/windows.fasta") as f:
        for line in f:
            if not line.startswith(">"):
                seqs.append(line.strip())
    return seqs


def kmer4(seqs):
    idx = {c: i for i, c in enumerate("ACGT")}
    F = np.zeros((len(seqs), 256), dtype=np.float32)
    for i, s in enumerate(seqs):
        arr = np.frombuffer(s.encode(), dtype=np.uint8)
        vals = np.full(len(arr), 255, np.uint8)
        for c, j in idx.items():
            vals[arr == ord(c)] = j
        if len(vals) < 4:
            continue
        code = np.zeros(len(vals) - 3, np.int64)
        ok = np.ones(len(vals) - 3, bool)
        for j in range(4):
            sl = vals[j:len(vals) - 3 + j]
            code = code * 4 + sl
            ok &= sl < 4
        np.add.at(F[i], code[ok], 1)
        F[i] /= max(1, F[i].sum())
    return F


def fit_eval(Xtr, ytr, Xte, yte):
    sc = StandardScaler().fit(Xtr)
    clf = LogisticRegression(max_iter=3000, C=1.0, class_weight="balanced")
    clf.fit(sc.transform(Xtr), ytr)
    p = clf.predict_proba(sc.transform(Xte))[:, 1]
    return roc_auc_score(yte, p), average_precision_score(yte, p), p


def main():
    df = pd.read_csv(f"{ROOT}/data/windows.tsv", sep="\t")
    df["y"] = (df.label == "plasmid").astype(int).values
    seqs = load_seqs()
    assert len(seqs) == len(df)

    emb_last = np.load(f"{ROOT}/results/emb_last.npy")
    emb_mid = np.load(f"{ROOT}/results/emb_mid.npy")
    out = {}

    # 1) 留一基因组：每个染色体基因组当作新物种测试
    chrom_groups = sorted(df[df.label == "chromosome"].group.unique())
    pl_groups = sorted(df[df.label == "plasmid"].group.unique())
    holdout_pl = set(pl_groups[::5])          # 20% 质粒留作测试正例
    is_hold_pl = df.group.isin(holdout_pl).values
    rows = []
    F = kmer4(seqs)
    y = df.y.values
    for g in chrom_groups:
        te = (df.group == g).values | is_hold_pl
        tr = ~te
        if y[tr].sum() == 0 or y[te].sum() == 0:
            continue
        for name, X in (("emb_last", emb_last), ("emb_mid", emb_mid), ("kmer4", F)):
            a, p, _ = fit_eval(X[tr], y[tr], X[te], y[te])
            rows.append({"genome": g, "feat": name, "auroc": a, "auprc": p,
                         "gc": float(df[df.group == g].gc.mean()), "n_win": int((df.group == g).sum())})
    logo = pd.DataFrame(rows)
    out["logo"] = logo.groupby("feat")[["auroc", "auprc"]].agg(["mean", "std", "min"]).round(4).to_dict()
    logo.to_csv(f"{ROOT}/results/logo.csv", index=False)

    # 2) GC 匹配子集上的中间层
    bins = np.arange(0.20, 0.81, 0.02)
    d = df.copy(); d["bin"] = pd.cut(d.gc, bins)
    keep = []
    for b, gg in d.groupby("bin", observed=True):
        n = min((gg.label == "plasmid").sum(), (gg.label == "chromosome").sum())
        for lab in ("plasmid", "chromosome"):
            sub = gg[gg.label == lab]
            if len(sub):
                keep.append(sub.sample(min(n, len(sub)), random_state=0))
    m = pd.concat(keep)
    idx = m.index.values
    gkf = GroupKFold(n_splits=5)
    for name, X in (("matched_mid", emb_mid), ("matched_last", emb_last)):
        oof = np.zeros(len(idx))
        y = df.y.values[idx]; grp = df.group.values[idx]
        for tr, te in gkf.split(X[idx], y, grp):
            sc = StandardScaler().fit(X[idx][tr])
            clf = LogisticRegression(max_iter=3000, class_weight="balanced").fit(sc.transform(X[idx][tr]), y[tr])
            oof[te] = clf.predict_proba(sc.transform(X[idx][te]))[:, 1]
        out[name] = {"auroc": float(roc_auc_score(y, oof)), "auprc": float(average_precision_score(y, oof)), "n": int(len(idx))}

    # 3) 打乱对照
    shuf_path = f"{ROOT}/results/emb_shuf_last.npy"
    if os.path.exists(shuf_path):
        s_last = np.load(shuf_path); s_mid = np.load(f"{ROOT}/results/emb_shuf_mid.npy")
        y = df.y.values; grp = df.group.values
        for name, X in (("shuf_last", s_last), ("shuf_mid", s_mid)):
            oof = np.zeros(len(y))
            for tr, te in GroupKFold(n_splits=5).split(X, y, grp):
                sc = StandardScaler().fit(X[tr])
                clf = LogisticRegression(max_iter=3000, class_weight="balanced").fit(sc.transform(X[tr]), y[tr])
                oof[te] = clf.predict_proba(sc.transform(X[te]))[:, 1]
            out[name] = {"auroc": float(roc_auc_score(y, oof)), "auprc": float(average_precision_score(y, oof))}

    json.dump(out, open(f"{ROOT}/results/probe2_results.json", "w"), indent=2)
    print(json.dumps(out, indent=2)[:4000])


if __name__ == "__main__":
    main()
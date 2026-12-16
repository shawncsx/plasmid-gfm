#!/usr/bin/env python
"""复制子可分性探针：GFM 表示 vs 组成基线，含 GC 匹配与分组交叉验证。"""
import json, os
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score, average_precision_score, balanced_accuracy_score

ROOT = "/path/to/plasmid_gfm_pilot"
rng = np.random.default_rng(0)


def kmer_features(seqs, k=4):
    idx = {c: i for i, c in enumerate("ACGT")}
    feats = np.zeros((len(seqs), 4 ** k), dtype=np.float32)
    for i, s in enumerate(seqs):
        arr = np.frombuffer(s.encode(), dtype=np.uint8)
        vals = np.full(len(arr), 255, dtype=np.uint8)
        for c, j in idx.items():
            vals[arr == ord(c)] = j
        if len(vals) < k:
            continue
        code = np.zeros(len(vals) - k + 1, dtype=np.int64)
        ok = np.ones(len(vals) - k + 1, dtype=bool)
        for j in range(k):
            code = code * 4 + vals[j:len(vals) - k + 1 + j]
            ok &= vals[j:len(vals) - k + 1 + j] < 4
        code = code[ok]
        np.add.at(feats[i], code, 1)
        feats[i] /= max(1, feats[i].sum())
    return feats


def cv_probe(X, y, groups, n_splits=5):
    gkf = GroupKFold(n_splits=n_splits)
    oof = np.zeros(len(y))
    for tr, te in gkf.split(X, y, groups):
        sc = StandardScaler().fit(X[tr])
        clf = LogisticRegression(max_iter=2000, C=1.0, class_weight="balanced")
        clf.fit(sc.transform(X[tr]), y[tr])
        oof[te] = clf.predict_proba(sc.transform(X[te]))[:, 1]
    return {
        "auroc": float(roc_auc_score(y, oof)),
        "auprc": float(average_precision_score(y, oof)),
        "bacc": float(balanced_accuracy_score(y, (oof > 0.5).astype(int))),
        "n": int(len(y)),
        "n_groups": int(len(set(groups))),
    }, oof


def gc_match(df, seed=0):
    """按 GC 分箱，每箱取两类最小公倍数，构造 GC 匹配子集。"""
    bins = np.arange(0.20, 0.81, 0.02)
    df = df.copy()
    df["bin"] = pd.cut(df.gc, bins)
    keep = []
    for b, g in df.groupby("bin", observed=True):
        n = min((g.label == "plasmid").sum(), (g.label == "chromosome").sum())
        for lab in ("plasmid", "chromosome"):
            sub = g[g.label == lab]
            if len(sub):
                keep.append(sub.sample(n=min(n, len(sub)), random_state=seed))
    return pd.concat(keep) if keep else df.iloc[:0]


def main():
    df = pd.read_csv(f"{ROOT}/data/windows.tsv", sep="\t")
    emb = np.load(f"{ROOT}/results/emb_last.npy")
    emb_mid = np.load(f"{ROOT}/results/emb_mid.npy")
    assert len(df) == len(emb), (len(df), len(emb))

    seqs = []
    with open(f"{ROOT}/data/windows.fasta") as f:
        for line in f:
            if not line.startswith(">"):
                seqs.append(line.strip())
    assert len(seqs) == len(df)

    df["y"] = (df.label == "plasmid").astype(int)
    y = df.y.values
    groups = df.group.values

    out = {}
    out["last_layer"], _ = cv_probe(emb, y, groups)
    out["mid_layer"], _ = cv_probe(emb_mid, y, groups)
    out["gc_only"], _ = cv_probe(df[["gc"]].values, y, groups)
    out["kmer4"], _ = cv_probe(kmer_features(seqs), y, groups)

    # GC 匹配子集
    m = gc_match(df)
    if len(m) > 50:
        idx = m.index.values
        out["matched_last"], _ = cv_probe(emb[idx], y[idx], groups[idx])
        out["matched_gc_only"], _ = cv_probe(df.loc[idx, ["gc"]].values, y[idx], groups[idx])
        out["matched_kmer4"], _ = cv_probe(kmer_features([seqs[i] for i in idx]), y[idx], groups[idx])
        out["matched_n"] = int(len(idx))
        out["matched_gc_mean"] = {k: float(df.loc[idx][df.loc[idx].label == k].gc.mean()) for k in ("plasmid", "chromosome")}

    out["data"] = {
        "n_windows": int(len(df)),
        "n_plasmid_groups": int(df[df.label == "plasmid"].group.nunique()),
        "n_chrom_groups": int(df[df.label == "chromosome"].group.nunique()),
        "gc_mean": {k: float(v) for k, v in df.groupby("label").gc.mean().items()},
        "gc_std": {k: float(v) for k, v in df.groupby("label").gc.std().items()},
    }

    # 表示空间的 GC 主导性：PC1 与 GC 的相关
    from sklearn.decomposition import PCA
    Z = StandardScaler().fit_transform(emb)
    p = PCA(n_components=10).fit(Z)
    pcs = p.transform(Z)
    out["pca"] = {
        "explained_var_top5": [float(v) for v in p.explained_variance_ratio_[:5]],
        "corr_pc1_gc": float(np.corrcoef(pcs[:, 0], df.gc)[0, 1]),
        "corr_pc2_gc": float(np.corrcoef(pcs[:, 1], df.gc)[0, 1]),
    }
    np.save(f"{ROOT}/results/pca10.npy", pcs)

    json.dump(out, open(f"{ROOT}/results/probe_results.json", "w"), indent=2, ensure_ascii=False)
    print(json.dumps(out, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
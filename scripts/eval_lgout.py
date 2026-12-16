#!/usr/bin/env python
"""Leave-genus-out 评测协议：每次留出一个宿主属做测试，其余属训练。

对每个任务、每个特征（L6 / L12 / 4-mer / GC）报告留出属上的 AUROC，
避免"随机划分"给出的虚高基线。Borreliella 等极端属单独保留、单独报告。
"""
import json, itertools, sys, os
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score, balanced_accuracy_score

ROOT = "/path/to/plasmid_gfm_pilot"
MIN_TEST = 40      # 留出属最少样本
MIN_TRAIN = 800    # 训练集最少样本


def read_fasta(path):
    head, buf = None, []
    for line in open(path):
        if line.startswith(">"):
            if head is not None:
                yield head, "".join(buf).upper()
            head, buf = line[1:].strip(), []
        else:
            buf.append(line.strip())
    if head is not None:
        yield head, "".join(buf).upper()


def kmer_mat(seqs, k=4):
    idx = {"".join(p): i for i, p in enumerate(itertools.product("ACGT", repeat=k))}
    X = np.zeros((len(seqs), 4 ** k), dtype=np.float32)
    for r, s in enumerate(seqs):
        for i in range(len(s) - k + 1):
            j = idx.get(s[i:i + k])
            if j is not None:
                X[r, j] += 1
        X[r] /= max(1, len(s) - k + 1)
    return X


def main():
    emb = sys.argv[1] if len(sys.argv) > 1 else f"{ROOT}/results/task_emb.npz"
    out_path = sys.argv[2] if len(sys.argv) > 2 else f"{ROOT}/results/lgout.json"
    z = np.load(emb)
    df = pd.read_csv(f"{ROOT}/data2/tasks.tsv", sep="\t")
    seqs = [s for _, s in read_fasta(f"{ROOT}/data2/tasks.fasta")]
    assert len(seqs) == len(df)
    cache = f"{ROOT}/results/tasks_4mer.npy"
    if os.path.exists(cache):
        gm = np.load(cache)
    else:
        gm = kmer_mat(seqs)
        np.save(cache, gm)
    print("4mer", gm.shape, flush=True)

    acc2genus = {}
    for line in open(f"{ROOT}/data2/meta_plasmids.jsonl"):
        d = json.loads(line)
        hd = d.get("header", "").split()
        acc2genus[d["accession"]] = hd[1] if len(hd) > 1 else "NA"
    df["genus"] = df.acc.map(acc2genus).fillna("NA")

    out = {}
    for t in ["T1", "T2", "T3"]:
        m = (df.task == t).values
        y = df.label.values[m]
        gn = df.genus.values[m]
        feats = {"L6": z["L6"][m], "L12": z["L12"][m], "4mer": gm[m], "gc": df.gc.values[m][:, None]}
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
            print("  ", t, g, {k: round(res[g][k][0], 3) for k in feats}, flush=True)
        keys = [k for k in res if k != "n_test"]
        summary = {}
        for name in ["L6", "L12", "4mer", "gc"]:
            vals = [res[g][name][0] for g in keys]
            summary[name] = [float(np.mean(vals)), float(np.std(vals)), float(np.min(vals)),
                             min(keys, key=lambda g: res[g][name][0]) if keys else None]
        out[t] = {"per_genus": res, "summary": summary, "n_genera": len(keys)}
        print(t, "genera", len(keys), flush=True)
        for name in ["L6", "L12", "4mer", "gc"]:
            s = summary[name]
            print("   %-4s mean %.3f +- %.3f  min %.3f (%s)" % (name, s[0], s[1], s[2], s[3]), flush=True)
    json.dump(out, open(out_path, "w"), indent=1)
    print("saved", out_path)


if __name__ == "__main__":
    main()
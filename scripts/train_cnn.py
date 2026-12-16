#!/usr/bin/env python
"""从零训练的 1D-CNN 基线（不依赖任何预训练权重）。

用法: train_cnn.py <tasks.fasta> <tasks.tsv> <tag>
同一 27/7 协议：27 个属训练，7 个留出属上测 AUROC。
"""
import json, sys
import numpy as np
import pandas as pd
import torch
import torch.nn as nn
from sklearn.metrics import roc_auc_score

ROOT = "/path/to/plasmid_gfm_pilot"
HOLD = ["Klebsiella", "Staphylococcus", "Enterococcus", "Levilactobacillus",
        "Acinetobacter", "Escherichia", "Borreliella"]
W = 500


def read_fasta(path):
    name, buf = None, []
    for line in open(path):
        if line.startswith(">"):
            if name is not None:
                yield "".join(buf)
            name, buf = line, []
        else:
            buf.append(line.strip())
    if name is not None:
        yield "".join(buf)


def one_hot(seq):
    m = np.zeros((4, W), dtype=np.float32)
    idx = {"A": 0, "C": 1, "G": 2, "T": 3}
    s = seq[:W]
    for i, ch in enumerate(s):
        j = idx.get(ch)
        if j is not None:
            m[j, i] = 1.0
    return m


class CNN(nn.Module):
    def __init__(self):
        super().__init__()
        self.net = nn.Sequential(
            nn.Conv1d(4, 64, 9, padding=4), nn.BatchNorm1d(64), nn.ReLU(), nn.MaxPool1d(4),
            nn.Conv1d(64, 128, 7, padding=3), nn.BatchNorm1d(128), nn.ReLU(), nn.MaxPool1d(4),
            nn.Conv1d(128, 128, 5, padding=2), nn.BatchNorm1d(128), nn.ReLU(), nn.MaxPool1d(4),
            nn.Conv1d(128, 256, 5, padding=2), nn.BatchNorm1d(256), nn.ReLU(),
            nn.AdaptiveMaxPool1d(1),
        )
        self.fc = nn.Sequential(nn.Flatten(), nn.Dropout(0.2), nn.Linear(256, 1))

    def forward(self, x):
        return self.fc(self.net(x)).squeeze(-1)


def main():
    fasta, tsvf, tag = sys.argv[1], sys.argv[2], sys.argv[3]
    task = sys.argv[4]
    df = pd.read_csv(tsvf, sep="\t")
    seqs = list(read_fasta(fasta))
    assert len(seqs) == len(df), (len(seqs), len(df))
    m = (df.task == task).values
    df = df[m].reset_index(drop=True)
    seqs = [s for s, keep in zip(seqs, m) if keep]
    acc2g = {}
    for line in open(f"{ROOT}/data2/meta_plasmids.jsonl"):
        d = json.loads(line)
        hd = d.get("header", "").split()
        acc2g[d["accession"]] = hd[1] if len(hd) > 1 else "NA"
    genus = df.acc.map(acc2g).values
    y = df.label.values.astype(np.float32)
    tr = ~np.isin(genus, HOLD)
    X = np.stack([one_hot(s) for s in seqs])
    print(tag, X.shape, "train", tr.sum(), flush=True)

    dev = "cuda:0"
    torch.manual_seed(0)
    model = CNN().to(dev)
    opt = torch.optim.AdamW(model.parameters(), lr=1e-3, weight_decay=1e-4)
    lossf = nn.BCEWithLogitsLoss()
    Xtr = torch.tensor(X[tr]); ytr = torch.tensor(y[tr])
    ds = torch.utils.data.TensorDataset(Xtr, ytr)
    dl = torch.utils.data.DataLoader(ds, batch_size=64, shuffle=True, num_workers=2)
    for ep in range(14):
        model.train()
        tot = 0.0
        for xb, yb in dl:
            xb, yb = xb.to(dev), yb.to(dev)
            opt.zero_grad()
            l = lossf(model(xb), yb)
            l.backward(); opt.step()
            tot += l.item()
        print(f"  ep {ep} loss {tot/len(dl):.4f}", flush=True)
    model.eval()
    with torch.no_grad():
        p = np.concatenate([model(torch.tensor(X[i:i+256]).to(dev)).cpu().numpy()
                            for i in range(0, len(X), 256)])
    out = {"train_auc": round(float(roc_auc_score(y[tr], p[tr])), 3)}
    vals = []
    for g in HOLD:
        m = genus == g
        if m.sum() > 20 and len(np.unique(y[m])) == 2:
            out[g] = round(float(roc_auc_score(y[m], p[m])), 3)
            vals.append(out[g])
    out["mean"] = round(float(np.mean(vals)), 3)
    out["min"] = round(float(np.min(vals)), 3)
    print(tag, out, flush=True)
    json.dump(out, open(f"{ROOT}/results/cnn_{tag}.json", "w"), indent=1)


if __name__ == "__main__":
    main()
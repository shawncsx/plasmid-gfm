"""诊断二：为什么同样的 head 在缓存嵌入上只能到 train AUROC 0.63 而逻辑回归 0.914。
试：全局 StandardScaler+Linear；LayerNorm+Linear 更大 lr；加 hidden 层。"""
import json, time
import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler

R = "/path/to/plasmid_gfm_pilot"
HOLD = ["Klebsiella", "Staphylococcus", "Enterococcus", "Levilactobacillus",
        "Acinetobacter", "Escherichia", "Borreliella"]
z = np.load(f"{R}/results/task_emb.npz")
df = pd.read_csv(f"{R}/data2/tasks.tsv", sep="\t")
acc2g = {}
for line in open(f"{R}/data2/meta_plasmids.jsonl"):
    d = json.loads(line); hd = d.get("header", "").split()
    acc2g[d["accession"]] = hd[1] if len(hd) > 1 else "NA"
df["genus"] = df.acc.map(acc2g).fillna("NA")

def run(X, y, tr, head, lr, tag):
    Xt = torch.tensor(X[tr], dtype=torch.float32); yt = torch.tensor(y[tr], dtype=torch.float32)
    torch.manual_seed(0)
    opt = torch.optim.AdamW(head.parameters(), lr=lr, weight_decay=0.0)
    t0 = time.time(); n = len(Xt); step = 0
    while step < 1500:
        perm = torch.randperm(n)
        for i in range(0, n, 8):
            b = perm[i:i + 8]
            loss = F.binary_cross_entropy_with_logits(head(Xt[b]).squeeze(-1), yt[b])
            loss.backward(); opt.step(); opt.zero_grad()
            step += 1
            if step >= 1500: break
    with torch.no_grad():
        s = torch.sigmoid(head(Xt).squeeze(-1)).numpy()
    print(tag, "train_auc %.3f  %.0fs" % (roc_auc_score(y[tr], s), time.time() - t0), flush=True)
    return s

for task in ["T3"]:
    m = (df.task == task).values
    X = z["L12"][m]; y = df.label.values[m]; g = df.genus.values[m]
    tr = ~np.isin(g, HOLD)
    d = X.shape[1]
    # (a) global StandardScaler
    sc = StandardScaler().fit(X[tr]); Xs = sc.transform(X)
    run(Xs, y, tr, nn.Sequential(nn.Linear(d, 1)), 1e-3, "scaler+linear lr1e-3")
    run(Xs, y, tr, nn.Sequential(nn.Linear(d, 1)), 1e-2, "scaler+linear lr1e-2")
    # (b) LayerNorm + higher lr
    run(X, y, tr, nn.Sequential(nn.LayerNorm(d), nn.Linear(d, 1)), 1e-2, "LN+linear lr1e-2")
    # (c) LN + hidden 128 + GELU
    run(X, y, tr, nn.Sequential(nn.LayerNorm(d), nn.Linear(d, 128), nn.GELU(), nn.Linear(128, 1)), 1e-3, "LN+128GELU lr1e-3")
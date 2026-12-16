"""CPU 离线诊断：在缓存的 L12 嵌入上，用与 train_clf.py 相同的 head（LayerNorm+Linear）
和优化器（AdamW lr 1e-3, bs 8, 1500 步）训练，看训练集 AUROC 能否到 0.9。
用来区分"特征问题"和"train_clf.py 在线前向/循环问题"。"""
import json, time
import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F
from sklearn.metrics import roc_auc_score
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

R = "/path/to/plasmid_gfm_pilot"
HOLD = ["Klebsiella", "Staphylococcus", "Enterococcus", "Levilactobacillus",
        "Acinetobacter", "Escherichia", "Borreliella"]
task = "T3"
z = np.load(f"{R}/results/task_emb.npz")
df = pd.read_csv(f"{R}/data2/tasks.tsv", sep="\t")
acc2g = {}
for line in open(f"{R}/data2/meta_plasmids.jsonl"):
    d = json.loads(line); hd = d.get("header", "").split()
    acc2g[d["accession"]] = hd[1] if len(hd) > 1 else "NA"
df["genus"] = df.acc.map(acc2g).fillna("NA")
m = (df.task == task).values
X = z["L12"][m]; y = df.label.values[m]; g = df.genus.values[m]
tr = ~np.isin(g, HOLD)
print("task", task, "n_train", tr.sum(), "n_test", (~tr).sum(), flush=True)

# 参照：逻辑回归
clf = make_pipeline(StandardScaler(), LogisticRegression(max_iter=600))
clf.fit(X[tr], y[tr])
print("LR train auc %.3f" % roc_auc_score(y[tr], clf.predict_proba(X[tr])[:, 1]), flush=True)

Xt = torch.tensor(X[tr], dtype=torch.float32); yt = torch.tensor(y[tr], dtype=torch.float32)
torch.manual_seed(0)
head = nn.Sequential(nn.LayerNorm(X.shape[1]), nn.Linear(X.shape[1], 1))
opt = torch.optim.AdamW(head.parameters(), lr=1e-3, weight_decay=0.0)
t0 = time.time(); n = len(Xt); step = 0
while step < 1500:
    perm = torch.randperm(n)
    for i in range(0, n, 8):
        b = perm[i:i + 8]
        logit = head(Xt[b]).squeeze(-1)
        loss = F.binary_cross_entropy_with_logits(logit, yt[b])
        loss.backward(); opt.step(); opt.zero_grad()
        if step % 300 == 0:
            with torch.no_grad():
                s = torch.sigmoid(head(Xt[:2048]).squeeze(-1)).numpy()
            print("step %d loss %.4f train_auc %.3f %.0fs" % (step, loss.item(), roc_auc_score(yt[:2048].numpy(), s), time.time() - t0), flush=True)
        step += 1
        if step >= 1500: break
with torch.no_grad():
    s = torch.sigmoid(head(Xt).squeeze(-1)).numpy()
print("offline head train_auc %.3f" % roc_auc_score(y[tr], s), flush=True)
with torch.no_grad():
    st = torch.sigmoid(head(torch.tensor(X[~tr], dtype=torch.float32)).squeeze(-1)).numpy()
print("offline head holdout per-genus:", {gg: round(float(roc_auc_score(y[~tr][g[~tr] == gg], st[g[~tr] == gg])), 3) for gg in HOLD}, flush=True)
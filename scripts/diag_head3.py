"""诊断三：步数是否是 train_clf 训练 AUC 低的唯一原因（Adam bs8 小步 vs 全批 LBFGS）。"""
import json, time
import numpy as np
import pandas as pd
import torch, torch.nn as nn, torch.nn.functional as F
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
m = (df.task == "T3").values
X = z["L12"][m]; y = df.label.values[m]; g = df.genus.values[m]
tr = ~np.isin(g, HOLD)
sc = StandardScaler().fit(X[tr]); Xs = sc.transform(X)
Xt = torch.tensor(Xs[tr], dtype=torch.float32); yt = torch.tensor(y[tr], dtype=torch.float32)
torch.manual_seed(0)
head = nn.Sequential(nn.Linear(X.shape[1], 1))
opt = torch.optim.AdamW(head.parameters(), lr=1e-3, weight_decay=0.0)
t0 = time.time(); n = len(Xt); step = 0
while step < 15000:
    perm = torch.randperm(n)
    for i in range(0, n, 8):
        b = perm[i:i + 8]
        loss = F.binary_cross_entropy_with_logits(head(Xt[b]).squeeze(-1), yt[b])
        loss.backward(); opt.step(); opt.zero_grad(); step += 1
        if step % 3000 == 0:
            with torch.no_grad():
                s = torch.sigmoid(head(Xt).squeeze(-1)).numpy()
            print("step %d train_auc %.3f %.0fs" % (step, roc_auc_score(y[tr], s), time.time() - t0), flush=True)
        if step >= 15000: break
with torch.no_grad():
    s = torch.sigmoid(head(Xt).squeeze(-1)).numpy()
print("final train_auc %.3f" % roc_auc_score(y[tr], s))
with torch.no_grad():
    st = torch.sigmoid(head(torch.tensor(Xs[~tr], dtype=torch.float32)).squeeze(-1)).numpy()
print("holdout:", {gg: round(float(roc_auc_score(y[~tr][g[~tr] == gg], st[g[~tr] == gg])), 3) for gg in HOLD})
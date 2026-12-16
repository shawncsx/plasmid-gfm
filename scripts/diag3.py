import numpy as np, pandas as pd
from sklearn.model_selection import GroupKFold
ROOT = "/path/to/plasmid_gfm_pilot"
df = pd.read_csv(f"{ROOT}/data2/windows.tsv", sep="\t")
y = (df.label == "plasmid").astype(int).values
common = sorted(set(df[df.label == "plasmid"].host) & set(df[df.label == "chromosome"].host))
print("common hosts", len(common), common[:6])
h = common[0]
m = (df.host == h).values
print("host", h, "n", m.sum(), "uniq", np.unique(y[m]), "shape", y[m].shape)
groups = df.group.values[m]
print("groups dtype", groups.dtype, "n groups", len(set(groups)))
for tr, te in GroupKFold(n_splits=5).split(np.zeros((m.sum(), 2)), y[m], groups):
    print(" fold", len(tr), np.unique(y[m][tr]), "test", np.unique(y[m][te]))
import numpy as np, pandas as pd
ROOT = "/path/to/plasmid_gfm_pilot"
df = pd.read_csv(f"{ROOT}/data2/windows.tsv", sep="\t")
print(df.columns.tolist(), df.shape)
print(df.head(2).to_string())
y = (df.label == "plasmid").astype(int).values
print("y unique", np.unique(y), y.dtype, y.shape)
print("host dtype", type(df["host"]), df["host"].isna().sum())
h = "Escherichia coli"
m = (df["host"] == h).values
print("m", m.dtype, m.shape, m.sum(), "y[m]", np.unique(y[m]))
emb = np.load(f"{ROOT}/results/emb2_mid.npy")
print("emb", emb.shape)
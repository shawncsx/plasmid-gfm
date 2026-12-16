#!/usr/bin/env python
"""核对：在线前向的 L12 mean-pool 是否与 embed_tasks.py 缓存一致。"""
import numpy as np, pandas as pd, torch
from transformers import AutoTokenizer, AutoModelForCausalLM

MODEL = "/path/to/models/models/Genos-m"
ROOT = "/path/to/plasmid_gfm_pilot"
tok = AutoTokenizer.from_pretrained(MODEL)
model = AutoModelForCausalLM.from_pretrained(MODEL, dtype=torch.bfloat16, device_map={"": "cuda:0"}).eval()
df = pd.read_csv(f"{ROOT}/data2/tasks.tsv", sep="\t")
z = np.load(f"{ROOT}/results/task_emb.npz")
seqs = []
for line in open(f"{ROOT}/data2/tasks.fasta"):
    if not line.startswith(">"):
        seqs.append(line.strip())
idx = df.index[df.task == "T3"][:64].tolist()
sub = [seqs[i] for i in idx]
enc = tok(sub, return_tensors="pt", padding=True, truncation=True, max_length=1024)
enc = {k: v.to("cuda:0") for k, v in enc.items()}
with torch.no_grad():
    out = model(**enc, output_hidden_states=True)
mask = enc["attention_mask"].unsqueeze(-1).float()
h = out.hidden_states[12].float()
pooled = ((h * mask).sum(1) / mask.sum(1).clamp(min=1)).cpu().numpy()
ref = z["L12"][idx]
cos = (pooled * ref).sum(1) / (np.linalg.norm(pooled, axis=1) * np.linalg.norm(ref, axis=1))
print("cos mean %.6f min %.6f" % (cos.mean(), cos.min()))
print("norm pooled %.2f ref %.2f" % (np.linalg.norm(pooled, axis=1).mean(), np.linalg.norm(ref, axis=1).mean()))
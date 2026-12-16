#!/usr/bin/env python
"""Measure DNABERT-2 BPE token length of 2 kb windows (CPU only)."""
import sys, numpy as np
from transformers import AutoTokenizer
tok = AutoTokenizer.from_pretrained("/Date/user/models/dnabert2", trust_remote_code=True)
def read_fasta(path):
    buf = []
    for line in open(path):
        if line.startswith(">"):
            if buf: yield "".join(buf); buf = []
        else: buf.append(line.strip())
    if buf: yield "".join(buf)
for t in ["t1w", "t2w", "t3w", "t2c", "t3c"]:
    lens = []
    for s in read_fasta(f"/path/to/plasmid_gfm_pilot/data2/{t}.fasta"):
        lens.append(len(tok(s, add_special_tokens=True)["input_ids"]))
    a = np.array(lens)
    print(t, "n", len(a), "mean", round(a.mean(), 1), "median", float(np.median(a)), "p95", float(np.percentile(a, 95)), "max", int(a.max()), "frac>512", round(float((a > 512).mean()), 4))
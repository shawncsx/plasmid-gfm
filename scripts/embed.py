#!/usr/bin/env python
"""用本地 Genos-m 提取 5kb 窗口的 mean-pooled 表示。

用法: python embed.py [fasta] [out_prefix]
产物 {prefix}_last.npy / {prefix}_mid.npy
"""
import json, os, sys, time
import numpy as np
import torch
from transformers import AutoTokenizer, AutoModelForCausalLM

MODEL = "/path/to/models/models/Genos-m"
ROOT = "/path/to/plasmid_gfm_pilot"
BATCH = 8
MAXLEN = 5120
MID_LAYER = 6


def read_fasta(path):
    name, buf = None, []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    yield name[1:].strip(), "".join(buf)
                name, buf = line, []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name[1:].strip(), "".join(buf)


def main():
    fasta = sys.argv[1] if len(sys.argv) > 1 else f"{ROOT}/data/windows.fasta"
    prefix = sys.argv[2] if len(sys.argv) > 2 else "emb"
    t0 = time.time()
    tok = AutoTokenizer.from_pretrained(MODEL)
    model = AutoModelForCausalLM.from_pretrained(MODEL, dtype=torch.bfloat16, device_map={"": "cuda:0"})
    model.eval()
    print("model ready %.1fs mem=%.1fGB" % (time.time() - t0, torch.cuda.memory_allocated(0) / 1e9), flush=True)

    seqs, names = [], []
    for head, seq in read_fasta(fasta):
        names.append(head)
        seqs.append(seq)
    print("windows", len(seqs), flush=True)

    last, mid = [], []
    n_done = 0
    with torch.no_grad():
        for i in range(0, len(seqs), BATCH):
            batch = seqs[i:i + BATCH]
            enc = tok(batch, return_tensors="pt", padding=True, truncation=True, max_length=MAXLEN)
            enc = {k: v.to("cuda:0") for k, v in enc.items()}
            out = model(**enc, output_hidden_states=True)
            mask = enc["attention_mask"].unsqueeze(-1).to(torch.float32)
            for hs, store in ((out.hidden_states[-1], last), (out.hidden_states[MID_LAYER], mid)):
                s = (hs.to(torch.float32) * mask).sum(1) / mask.sum(1).clamp(min=1)
                store.append(s.cpu().numpy().astype(np.float32))
            n_done += len(batch)
            if (i // BATCH) % 40 == 0:
                el = time.time() - t0
                print(f"  {n_done}/{len(seqs)}  {n_done*5000/el/1000:.0f}k nt/s  {el/60:.1f}min", flush=True)

    last = np.concatenate(last, 0)
    mid = np.concatenate(mid, 0)
    os.makedirs(f"{ROOT}/results", exist_ok=True)
    np.save(f"{ROOT}/results/{prefix}_last.npy", last)
    np.save(f"{ROOT}/results/{prefix}_mid.npy", mid)
    json.dump(names, open(f"{ROOT}/results/{prefix}_index.json", "w"))
    print("saved", last.shape, mid.shape, "%.1f min" % ((time.time() - t0) / 60), flush=True)


if __name__ == "__main__":
    main()
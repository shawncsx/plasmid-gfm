#!/usr/bin/env python
"""一次前向抽 12 层表示（真实 + 打乱各一遍），供层扫描使用。"""
import json, os, sys, time
import numpy as np
import torch
from transformers import AutoTokenizer, AutoModelForCausalLM

MODEL = "/path/to/models/models/Genos-m"
ROOT = "/path/to/plasmid_gfm_pilot"
BATCH = 8
MAXLEN = 5120
LAYERS = list(range(1, 13))


def read_fasta(path):
    head, buf = None, []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if head is not None:
                    yield head[1:].strip(), "".join(buf)
                head, buf = line, []
            else:
                buf.append(line.strip())
    if head is not None:
        yield head[1:].strip(), "".join(buf)


def run(model, tok, fasta, out_npz):
    seqs = [s for _, s in read_fasta(fasta)]
    store = {l: [] for l in LAYERS}
    t0 = time.time()
    with torch.no_grad():
        for i in range(0, len(seqs), BATCH):
            enc = tok(seqs[i:i + BATCH], return_tensors="pt", padding=True, truncation=True, max_length=MAXLEN)
            enc = {k: v.to("cuda:0") for k, v in enc.items()}
            out = model(**enc, output_hidden_states=True)
            mask = enc["attention_mask"].unsqueeze(-1).to(torch.float32)
            for l in LAYERS:
                h = out.hidden_states[l].to(torch.float32)
                store[l].append(((h * mask).sum(1) / mask.sum(1).clamp(min=1)).cpu().numpy().astype(np.float32))
            if (i // BATCH) % 50 == 0:
                print(f"  {i}/{len(seqs)} {time.time()-t0:.0f}s", flush=True)
    np.savez_compressed(out_npz, **{f"L{l}": np.concatenate(v, 0) for l, v in store.items()})
    print("saved", out_npz, "%.1f min" % ((time.time() - t0) / 60), flush=True)


def main():
    tok = AutoTokenizer.from_pretrained(MODEL)
    model = AutoModelForCausalLM.from_pretrained(MODEL, dtype=torch.bfloat16, device_map={"": "cuda:0"})
    model.eval()
    run(model, tok, f"{ROOT}/data/windows.fasta", f"{ROOT}/results/layers_real.npz")
    run(model, tok, f"{ROOT}/data/windows_shuf.fasta", f"{ROOT}/results/layers_shuf.npz")


if __name__ == "__main__":
    main()
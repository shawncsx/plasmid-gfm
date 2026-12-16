#!/usr/bin/env python
"""P1-4: extract frozen embeddings from GENERanno-prokaryote-0.5b-base
(GenerTeam; 500M dense, bidirectional, 8 kb context, single-nucleotide, 28
layers, hidden 1280) for 2 kb task windows.

Usage:
  HF_ENDPOINT=https://hf-mirror.com python embed_generanno.py <fasta> <out.npz> [maxlen] [layers]
Default model path: /Date/user/models/generanno_prokaryote_0.5b_base
"""
import argparse
import time

import numpy as np
import torch
from transformers import AutoModelForMaskedLM, AutoTokenizer

ROOT = "/path/to/plasmid_gfm_pilot"
MODEL = "/Date/user/models/generanno_prokaryote_0.5b_base"
BATCH = 8


def read_fasta(path):
    head, buf = None, []
    for line in open(path):
        if line.startswith(">"):
            if head is not None:
                yield "".join(buf)
            head, buf = line, []
        else:
            buf.append(line.strip())
    if head is not None:
        yield "".join(buf)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fasta")
    ap.add_argument("out_npz")
    ap.add_argument("--maxlen", type=int, default=2048)
    ap.add_argument("--layers", default="12,18,24,28")
    ap.add_argument("--model", default=MODEL)
    ap.add_argument("--batch", type=int, default=BATCH)
    args = ap.parse_args()
    layers = [int(x) for x in args.layers.split(",")]
    tok = AutoTokenizer.from_pretrained(args.model, trust_remote_code=True)
    model = AutoModelForMaskedLM.from_pretrained(
        args.model, trust_remote_code=True, torch_dtype=torch.bfloat16
    ).eval().to("cuda:0")
    seqs = list(read_fasta(args.fasta))
    print("windows", len(seqs), "maxlen", args.maxlen, "layers", layers, flush=True)
    store = {l: [] for l in layers}
    t0 = time.time()
    with torch.no_grad():
        for i in range(0, len(seqs), args.batch):
            batch = ["<s>" + s for s in seqs[i:i + args.batch]]
            enc = tok(batch, add_special_tokens=False, return_tensors="pt",
                      padding=True, truncation=True, max_length=args.maxlen)
            enc = {k: v.to("cuda:0") for k, v in enc.items()}
            out = model(**enc, output_hidden_states=True)
            mask = enc["attention_mask"].unsqueeze(-1).to(torch.float32)
            denom = mask.sum(1).clamp(min=1)
            hs = out.hidden_states
            for l in layers:
                h = hs[l].to(torch.float32)
                store[l].append(((h * mask).sum(1) / denom).cpu().numpy().astype(np.float32))
            if (i // args.batch) % 50 == 0:
                print(f"  {i}/{len(seqs)} {time.time()-t0:.0f}s", flush=True)
    np.savez_compressed(args.out_npz, **{f"L{l}": np.concatenate(v, 0) for l, v in store.items()})
    print("saved", args.out_npz, "%.1f min" % ((time.time() - t0) / 60), flush=True)


if __name__ == "__main__":
    main()
#!/usr/bin/env python
"""对照基座嵌入：DNABERT-2 / Nucleotide Transformer v2。

用法: embed_bench.py <dnabert2|nt500> <fasta> <out.npz> [maxlen] [chunks]
chunks>1 时把每条序列等分成 chunks 段分别编码再平均（DNABERT-2 上限 512 token，
2kb 窗口需要这个折中；所有方法在同一条序列上用的是同一段拼接逻辑）。
"""
import sys, time
import numpy as np
import torch
from transformers import AutoTokenizer, AutoModel, AutoConfig

PATHS = {"dnabert2": "/Date/user/models/dnabert2",
         "nt500": "/Date/user/models/nt500"}
BATCH = {"dnabert2": 24, "nt500": 16}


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


def chunks_of(s, k):
    if k <= 1:
        return [s]
    n = len(s) // k
    out = [s[i * n:(i + 1) * n] for i in range(k)]
    out[-1] = s[(k - 1) * n:]
    return [c for c in out if c]


def main():
    key, fasta, out_npz = sys.argv[1], sys.argv[2], sys.argv[3]
    maxlen = int(sys.argv[4]) if len(sys.argv) > 4 else 512
    nchunk = int(sys.argv[5]) if len(sys.argv) > 5 else 1
    path = PATHS[key]
    tok = AutoTokenizer.from_pretrained(path, trust_remote_code=True, use_fast=True)
    cfg = AutoConfig.from_pretrained(path, trust_remote_code=True)
    # transformers 5.x 去掉了 BertConfig.pad_token_id，DNABERT-2 的远端代码仍会读它
    for attr, val in (("pad_token_id", 0), ("sep_token_id", 1)):
        if getattr(cfg, attr, None) is None:
            setattr(cfg, attr, val)
    model = AutoModel.from_pretrained(path, config=cfg, trust_remote_code=True, dtype=torch.float32,
                                      device_map={"": "cuda:0"}).eval()
    nlayer = model.config.num_hidden_layers
    seqs = list(read_fasta(fasta))
    print(f"{key} windows={len(seqs)} layers={nlayer} maxlen={maxlen} chunks={nchunk}", flush=True)

    store = {l: [] for l in range(nlayer + 1)}
    t0 = time.time()
    bs = BATCH[key]
    with torch.no_grad():
        for i in range(0, len(seqs), bs):
            batch = seqs[i:i + bs]
            acc = None
            for c in range(nchunk):
                parts = [chunks_of(s, nchunk)[c] for s in batch]
                enc = tok(parts, return_tensors="pt", padding=True,
                          truncation=True, max_length=maxlen)
                enc = {k: v.to("cuda:0") for k, v in enc.items()}
                out = model(**enc, output_hidden_states=True)
                mask = enc["attention_mask"].unsqueeze(-1).to(torch.float32)
                denom = mask.sum(1).clamp(min=1)
                hids = [((h.to(torch.float32) * mask).sum(1) / denom).cpu().numpy() for h in out.hidden_states]
                acc = hids if acc is None else [a + b for a, b in zip(acc, hids)]
            for l in range(nlayer + 1):
                store[l].append((acc[l] / nchunk).astype(np.float32))
            if (i // bs) % 100 == 0:
                print(f"  {i}/{len(seqs)} {time.time()-t0:.0f}s", flush=True)

    np.savez_compressed(out_npz, **{f"L{l}": np.concatenate(v, 0) for l, v in store.items()})
    print("saved", out_npz, "%.1f min" % ((time.time() - t0) / 60), flush=True)


if __name__ == "__main__":
    main()
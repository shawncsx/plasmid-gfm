#!/usr/bin/env python
"""Nucleotide Transformer v2 (50M multi-species) 嵌入，跑在 venv_tf4 (transformers 4.46.3) 下。

用法: embed_nt.py <fasta> <out.npz> [maxlen]
与 embed_bench.py 同样的 mean-pool 口径（基于 attention_mask，含特殊 token）。
"""
import sys, time
import numpy as np
import torch
from transformers import AutoTokenizer, AutoModel
from transformers.dynamic_module_utils import get_class_from_dynamic_module

PATH = "/Date/user/models/nt50"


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
    fasta, out_npz = sys.argv[1], sys.argv[2]
    maxlen = int(sys.argv[3]) if len(sys.argv) > 3 else 1024
    tok = AutoTokenizer.from_pretrained(PATH, trust_remote_code=True)
    cls = get_class_from_dynamic_module("modeling_esm.EsmModel", PATH)
    model = cls.from_pretrained(PATH, torch_dtype=torch.float32,
                                device_map={"": "cuda:0"}).eval()
    nlayer = model.config.num_hidden_layers
    seqs = list(read_fasta(fasta))
    print(f"nt50 windows={len(seqs)} layers={nlayer} maxlen={maxlen} hidden={model.config.hidden_size}", flush=True)
    store = {l: [] for l in range(nlayer + 1)}
    bs = 32
    t0 = time.time()
    with torch.no_grad():
        for i in range(0, len(seqs), bs):
            batch = seqs[i:i + bs]
            enc = tok(batch, return_tensors="pt", padding=True, truncation=True, max_length=maxlen)
            enc = {k: v.to("cuda:0") for k, v in enc.items()}
            out = model(**enc, output_hidden_states=True)
            mask = enc["attention_mask"].unsqueeze(-1).to(torch.float32)
            denom = mask.sum(1).clamp(min=1)
            hids = [((h.to(torch.float32) * mask).sum(1) / denom).cpu().numpy() for h in out.hidden_states]
            for l in range(nlayer + 1):
                store[l].append(hids[l].astype(np.float32))
            if (i // bs) % 50 == 0:
                print(f"  {i}/{len(seqs)} {time.time()-t0:.0f}s", flush=True)
    np.savez_compressed(out_npz, **{f"L{l}": np.concatenate(v, 0) for l, v in store.items()})
    print("saved", out_npz, "%.1f min" % ((time.time() - t0) / 60), flush=True)


if __name__ == "__main__":
    main()
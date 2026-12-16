#!/usr/bin/env python
"""DNABERT-2 嵌入（hooks 取指定层，均值池化）。

用法: embed_dna.py <fasta> <out.npz> [maxlen] [chunks] [layers]
必须在 transformers 4.x 环境运行（/Date/user/venv_tf4/bin/python）。
"""
import sys
import numpy as np
import torch
from transformers import AutoTokenizer
from transformers.dynamic_module_utils import get_class_from_dynamic_module

PATH = "/Date/user/models/dnabert2"
BATCH = 32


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
    fasta, out_npz = sys.argv[1], sys.argv[2]
    maxlen = int(sys.argv[3]) if len(sys.argv) > 3 else 512
    nchunk = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    want = [int(x) for x in (sys.argv[5].split(",") if len(sys.argv) > 5 else ["6", "12"])]

    tok = AutoTokenizer.from_pretrained(PATH, trust_remote_code=True)
    Cls = get_class_from_dynamic_module("bert_layers.BertModel", PATH)
    sys.modules["transformers_modules.dnabert2.bert_layers"].flash_attn_qkvpacked_func = None
    base = Cls.from_pretrained(PATH).eval().to("cuda:0")
    # 该实现不返回 hidden_states，且层输出是 unpad 的：
    # 取第 l 层表示的办法是把 encoder 截断到 l 层，用整模型输出（已 pad 回）。
    models = {}
    nlayer = base.config.num_hidden_layers
    for l in want:
        if l >= nlayer:
            models[l] = base
        else:
            import copy
            m = copy.deepcopy(base)
            m.encoder.layer = m.encoder.layer[:l]
            models[l] = m
    print(f"windows={len(list(read_fasta(fasta)))} maxlen={maxlen} chunks={nchunk} layers={want}", flush=True)
    seqs = list(read_fasta(fasta))
    acc = {l: [] for l in want}
    import time
    t0 = time.time()
    with torch.no_grad():
        for i in range(0, len(seqs), BATCH):
            batch = seqs[i:i + BATCH]
            got = {l: None for l in want}
            for c in range(nchunk):
                parts = [chunks_of(s, nchunk)[c] for s in batch]
                enc = tok(parts, return_tensors="pt", padding=True, truncation=True, max_length=maxlen)
                enc = {k: v.to("cuda:0") for k, v in enc.items()}
                mask = enc["attention_mask"].unsqueeze(-1).to(torch.float32)
                denom = mask.sum(1).clamp(min=1)
                for l in want:
                    h = models[l](**enc)[0].to(torch.float32)
                    h = ((h * mask).sum(1) / denom).cpu().numpy()
                    got[l] = h if got[l] is None else got[l] + h
            for l in want:
                acc[l].append((got[l] / nchunk).astype(np.float32))
            if (i // BATCH) % 100 == 0:
                print(f"  {i}/{len(seqs)} {time.time()-t0:.0f}s", flush=True)
    np.savez_compressed(out_npz, **{f"L{l}": np.concatenate(v, 0) for l, v in acc.items()})
    print("saved", out_npz, "%.1f min" % ((time.time() - t0) / 60), flush=True)


if __name__ == "__main__":
    main()
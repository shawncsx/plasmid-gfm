#!/usr/bin/env python
"""Fast embedding for temporal holdout: batch 32 by default, saves L12 only."""
import os
import sys
import time

import numpy as np
import torch
from transformers import AutoTokenizer, AutoModelForCausalLM
from peft import PeftModel

MODEL = "/path/to/models/models/Genos-m"
BATCH = int(os.environ.get("BATCH", "32"))
LAYERS = [12]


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
    adapter, fasta, out_npz = sys.argv[1], sys.argv[2], sys.argv[3]
    maxlen = int(sys.argv[4]) if len(sys.argv) > 4 else 2048
    dev = os.environ.get("EMB_DEVICE", "cuda:0")
    tok = AutoTokenizer.from_pretrained(MODEL)
    base = AutoModelForCausalLM.from_pretrained(MODEL, dtype=torch.bfloat16, device_map={"": dev})
    model = PeftModel.from_pretrained(base, adapter)
    model.eval()
    seqs = list(read_fasta(fasta))
    print("windows", len(seqs), "maxlen", maxlen, "batch", BATCH, "device", dev, flush=True)
    store = {l: [] for l in LAYERS}
    t0 = time.time()
    with torch.no_grad():
        for i in range(0, len(seqs), BATCH):
            enc = tok(seqs[i:i + BATCH], return_tensors="pt", padding=True, truncation=True, max_length=maxlen)
            enc = {k: v.to(dev) for k, v in enc.items()}
            out = model(**enc, output_hidden_states=True)
            mask = enc["attention_mask"].unsqueeze(-1).to(torch.float32)
            for l in LAYERS:
                h = out.hidden_states[l].to(torch.float32)
                store[l].append(((h * mask).sum(1) / mask.sum(1).clamp(min=1)).cpu().numpy().astype(np.float32))
            if (i // BATCH) % 20 == 0:
                print(f"  {i}/{len(seqs)} {time.time()-t0:.0f}s", flush=True)
    np.savez_compressed(out_npz, **{f"L{l}": np.concatenate(v, 0) for l, v in store.items()})
    print("saved", out_npz, "%.1f min" % ((time.time() - t0) / 60), flush=True)


if __name__ == "__main__":
    main()

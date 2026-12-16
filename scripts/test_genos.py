#!/usr/bin/env python
"""最小验证：能否在 GPU1 上加载本地 Genos-m 并取到嵌入。"""
import os, sys, time, json
import torch
from transformers import AutoTokenizer, AutoModelForCausalLM

MODEL = "/path/to/models/models/Genos-m"

def main():
    print("torch", torch.__version__, "cuda", torch.cuda.is_available(), torch.cuda.device_count())
    import transformers
    print("transformers", transformers.__version__)
    t0 = time.time()
    tok = AutoTokenizer.from_pretrained(MODEL)
    print("tokenizer loaded %.1fs vocab=%d" % (time.time() - t0, len(tok)))
    seq = "ATGCGTACGTTAGCCGGTACGTAGCTAGCTAGCATCGATCGTAGCTAGCTAGCATCGATCGATCGATCGTAGCTAGCTA"
    ids = tok(seq)["input_ids"]
    print("len(seq)=%d tokens=%d head=%s" % (len(seq), len(ids), ids[:12]))

    t0 = time.time()
    model = AutoModelForCausalLM.from_pretrained(MODEL, dtype=torch.bfloat16, device_map={"": "cuda:0"})
    model.eval()
    print("model loaded %.1fs params=%.2fB" % (time.time() - t0, sum(p.numel() for p in model.parameters()) / 1e9))
    print("mem_alloc %.2f GB" % (torch.cuda.memory_allocated(0) / 1e9))

    # 5kb 随机序列，测吞吐
    import random
    random.seed(0)
    long_seq = "".join(random.choice("ACGT") for _ in range(5000))
    batch = tok([long_seq] * 4, return_tensors="pt", padding=True).to("cuda:0")
    with torch.no_grad():
        t0 = time.time()
        out = model(**batch, output_hidden_states=True)
        dt = time.time() - t0
    h = out.hidden_states[-1]
    print("hidden", tuple(h.shape), "dtype", h.dtype, "time %.2fs for 4x5000nt -> %.0f nt/s" % (dt, 4 * 5000 / dt))
    emb = h.mean(dim=1)
    print("emb", tuple(emb.shape), float(emb.float().abs().mean()))
    print("OK")

if __name__ == "__main__":
    main()
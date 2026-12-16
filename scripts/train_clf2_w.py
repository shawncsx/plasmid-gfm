#!/usr/bin/env python
"""P2-6: end-to-end supervised fine-tuning (LoRA + linear head) at 2 kb.

Direct 2 kb port of train_clf2.py: same LoRA r=16 / alpha=32 on q,k,v,o, same
layer-12 mean-pooled features, same standardized head, same losses; only the
task files (t1w/t2w/t3w), maxlen=2048, and batch size (default 8; lower if OOM)
change. Usage:
  python train_clf2_w.py --task T1 --seed 0 --out clf2_2k_T1_s0
  python train_clf2_w.py --task T2 --seed 1 --out clf2_2k_T2_s1
"""
import argparse
import json
import random
import time

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F
from sklearn.metrics import roc_auc_score
from torch.utils.data import Dataset, DataLoader
from transformers import AutoTokenizer, AutoModelForCausalLM
from peft import LoraConfig, get_peft_model

MODEL = "/path/to/models/models/Genos-m"
ROOT = "/path/to/plasmid_gfm_pilot"
HOLDOUT = ["Klebsiella", "Staphylococcus", "Enterococcus", "Levilactobacillus",
           "Acinetobacter", "Escherichia", "Borreliella"]


def read_fasta(path):
    head, buf = None, []
    for line in open(path):
        if line.startswith(">"):
            if head is not None:
                yield head, "".join(buf)
            head, buf = line[1:].strip(), []
        else:
            buf.append(line.strip())
    if head is not None:
        yield head, "".join(buf)


def genus_map():
    g = {}
    for line in open(f"{ROOT}/data2/meta_plasmids.jsonl"):
        d = json.loads(line)
        hd = d.get("header", "").split()
        g[d["accession"]] = hd[1] if len(hd) > 1 else "NA"
    return g


class DS(Dataset):
    def __init__(self, items):
        self.items = items
    def __len__(self):
        return len(self.items)
    def __getitem__(self, i):
        return self.items[i]


def collate(batch, tok, maxlen):
    seqs = [s[:maxlen] for s, _ in batch]
    enc = tok(seqs, return_tensors="pt", padding="max_length", truncation=True, max_length=maxlen)
    y = torch.tensor([l for _, l in batch], dtype=torch.float32)
    return enc["input_ids"], enc["attention_mask"], y


def pooled_layer(out_h, mask, layer):
    h = out_h[layer].float()
    m = mask.unsqueeze(-1).to(torch.float32)
    return (h * m).sum(1) / m.sum(1).clamp(min=1)


@torch.no_grad()
def feature_stats(model, tok, train, layer, maxlen, n=2048, bs=8):
    sub = train[:n]
    feats = []
    for i in range(0, len(sub), bs):
        ids, mask, _ = collate(sub[i:i + bs], tok, maxlen)
        ids, mask = ids.to("cuda:0"), mask.to("cuda:0")
        out = model(input_ids=ids, attention_mask=mask, output_hidden_states=True)
        feats.append(pooled_layer(out.hidden_states, mask, layer).cpu())
    X = torch.cat(feats, 0)
    return X.mean(0), X.std(0).clamp(min=1e-4)


@torch.no_grad()
def evaluate(model, head, tok, test, layer, maxlen, bs=16):
    model.eval()
    scores, labels, gs = [], [], []
    for i in range(0, len(test), bs):
        batch = test[i:i + bs]
        ids, mask, _ = collate([(s, l) for s, l, _ in batch], tok, maxlen)
        ids, mask = ids.to("cuda:0"), mask.to("cuda:0")
        out = model(input_ids=ids, attention_mask=mask, output_hidden_states=True)
        p = pooled_layer(out.hidden_states, mask, layer)
        scores += torch.sigmoid(head(p).squeeze(-1)).cpu().tolist()
        labels += [l for _, l, _ in batch]
        gs += [g for _, _, g in batch]
    scores = np.array(scores); labels = np.array(labels); gs = np.array(gs)
    res = {"per_genus": {}}
    for g in sorted(set(gs)):
        m = gs == g
        if len(np.unique(labels[m])) < 2:
            continue
        res["per_genus"][g] = round(float(roc_auc_score(labels[m], scores[m])), 4)
    vals = list(res["per_genus"].values())
    res["mean"] = round(float(np.mean(vals)), 4)
    res["min"] = round(float(np.min(vals)), 4)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--task", default="T2", choices=["T1", "T2", "T3"])
    ap.add_argument("--tsv", default="")
    ap.add_argument("--fasta", default="")
    ap.add_argument("--out", default="")
    ap.add_argument("--steps", type=int, default=3000)
    ap.add_argument("--bs", type=int, default=8)
    ap.add_argument("--lr_lora", type=float, default=1e-4)
    ap.add_argument("--lr_head", type=float, default=1e-3)
    ap.add_argument("--r", type=int, default=16)
    ap.add_argument("--layer", type=int, default=12)
    ap.add_argument("--maxlen", type=int, default=2048)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    random.seed(args.seed); np.random.seed(args.seed); torch.manual_seed(args.seed)

    tag = {"T1": "t1w", "T2": "t2w", "T3": "t3w"}[args.task]
    tsv = args.tsv or f"{ROOT}/data2/{tag}.tsv"
    fasta = args.fasta or f"{ROOT}/data2/{tag}.fasta"
    gm = genus_map()
    df = pd.read_csv(tsv, sep="\t")
    seqs = {}
    for h, s in read_fasta(fasta):
        parts = h.split("|")
        if len(parts) >= 3:
            seqs[(parts[1], int(parts[2]))] = s
    rows = []
    for _, r in df.iterrows():
        key = (r.acc, int(r.pos))
        if key in seqs:
            rows.append((seqs[key], int(r.label), gm.get(r.acc, "NA"), r.acc))
    train = [(s, l) for s, l, g, a in rows if g not in HOLDOUT]
    test = [(s, l, g) for s, l, g, a in rows if g in HOLDOUT]
    print(f"task {args.task} 2kb seed {args.seed} train {len(train)} test {len(test)} maxlen {args.maxlen}", flush=True)

    tok = AutoTokenizer.from_pretrained(MODEL)
    base = AutoModelForCausalLM.from_pretrained(MODEL, dtype=torch.bfloat16, device_map={"": "cuda:0"})
    base.gradient_checkpointing_enable()
    model = get_peft_model(base, LoraConfig(r=args.r, lora_alpha=2 * args.r, lora_dropout=0.05,
                                            bias="none", target_modules=["q_proj", "k_proj", "v_proj", "o_proj"],
                                            task_type="CAUSAL_LM"))
    model.print_trainable_parameters()
    mu, sd = feature_stats(model, tok, train, args.layer, args.maxlen, bs=args.bs)
    mu, sd = mu.to("cuda:0"), sd.to("cuda:0")
    head = nn.Linear(model.config.hidden_size, 1).to("cuda:0")
    nn.init.zeros_(head.bias)
    lora_params = [p for p in model.parameters() if p.requires_grad]
    opt = torch.optim.AdamW([
        {"params": lora_params, "lr": args.lr_lora, "weight_decay": 0.01},
        {"params": head.parameters(), "lr": args.lr_head, "weight_decay": 0.0},
    ])

    def logits_from(h):
        return head((h - mu) / sd).squeeze(-1)

    rng = random.Random(args.seed)
    model.train()
    t0 = time.time()
    step = 0
    while step < args.steps:
        rng.shuffle(train)
        for i in range(0, len(train), args.bs):
            batch = train[i:i + args.bs]
            if len(batch) < 2:
                continue
            ids, mask, y = collate(batch, tok, args.maxlen)
            ids, mask, y = ids.to("cuda:0"), mask.to("cuda:0"), y.to("cuda:0")
            out = model(input_ids=ids, attention_mask=mask, output_hidden_states=True)
            h = pooled_layer(out.hidden_states, mask, args.layer)
            loss = F.binary_cross_entropy_with_logits(logits_from(h), y)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(lora_params + list(head.parameters()), 1.0)
            opt.step(); opt.zero_grad()
            if step % 100 == 0:
                model.eval()
                sub = train[:256]
                s2_parts, y2_parts = [], []
                with torch.no_grad():
                    for j in range(0, len(sub), 16):
                        ids2, mask2, y2b = collate(sub[j:j + 16], tok, args.maxlen)
                        ids2, mask2 = ids2.to("cuda:0"), mask2.to("cuda:0")
                        o2 = model(input_ids=ids2, attention_mask=mask2, output_hidden_states=True)
                        s2_parts.append(torch.sigmoid(logits_from(pooled_layer(o2.hidden_states, mask2, args.layer))).cpu().numpy())
                        y2_parts.append(y2b.numpy())
                s2 = np.concatenate(s2_parts); y2 = np.concatenate(y2_parts)
                tr_auc = roc_auc_score(y2, s2)
                print(f"step {step} loss {loss.item():.4f} train_auc {tr_auc:.3f} "
                      f"{step*args.bs/(time.time()-t0):.1f} win/s", flush=True)
                model.train()
            step += 1
            if step >= args.steps:
                break

    res = evaluate(model, head, tok, test, args.layer, args.maxlen)
    res.update({"task": args.task, "init": "base", "steps": args.steps, "bs": args.bs,
                "lr_lora": args.lr_lora, "lr_head": args.lr_head, "layer": args.layer,
                "maxlen": args.maxlen, "seed": args.seed, "n_train": len(train), "n_test": len(test),
                "tsv": tsv, "fasta": fasta})
    print(json.dumps(res, indent=1), flush=True)
    name = args.out or f"clf2_2k_{args.task}_s{args.seed}"
    out_path = f"{ROOT}/results/{name}.json"
    json.dump(res, open(out_path, "w"), indent=1)
    print("saved", out_path, flush=True)


if __name__ == "__main__":
    main()
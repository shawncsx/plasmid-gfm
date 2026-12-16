#!/usr/bin/env python
"""监督式 LoRA 分类器：leave-7-genera-out 训练/评测，用于检验继续预训练是否带来跨属增益。

【已弃用 2026-12-16】这条分支不再使用：训练集 AUROC 只有 0.63，诊断（diag_head.py /
diag_head2.py / diag_head3.py）表明是 head 设计 + 步数预算不足（同款 head 在缓存嵌入上
也只有 0.633；StandardScaler+Linear 加步数到 15k 才回到 0.811）。论文不依赖该分支，
详见 pilot-report.md 第二十三节。

用法:
  python train_clf.py --task T3 --init base  --out clf_T3_base
  python train_clf.py --task T3 --init lora_run2 --out clf_T3_lora
"""
import argparse, json, os, random, time
import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.utils.data import Dataset, DataLoader
from transformers import AutoTokenizer, AutoModelForCausalLM
from peft import LoraConfig, get_peft_model, PeftModel
from sklearn.metrics import roc_auc_score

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


def collate(batch, tok, maxlen=512):
    seqs = [s[:maxlen] for s, _ in batch]
    enc = tok(seqs, return_tensors="pt", padding="max_length", truncation=True, max_length=maxlen)
    y = torch.tensor([l for _, l in batch], dtype=torch.float32)
    return enc["input_ids"], enc["attention_mask"], y


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--task", default="T3")
    ap.add_argument("--init", default="base")
    ap.add_argument("--out", default="")
    ap.add_argument("--steps", type=int, default=1500)
    ap.add_argument("--bs", type=int, default=8)
    ap.add_argument("--lr", type=float, default=1e-5)
    ap.add_argument("--lr_head", type=float, default=1e-3)
    ap.add_argument("--head_only", type=int, default=200)
    ap.add_argument("--r", type=int, default=16)
    ap.add_argument("--maxlen", type=int, default=512)
    args = ap.parse_args()

    gm = genus_map()
    df = pd.read_csv(f"{ROOT}/data2/tasks.tsv", sep="\t")
    df = df[df.task == args.task].reset_index(drop=True)
    seqs = {}
    for h, s in read_fasta(f"{ROOT}/data2/tasks.fasta"):
        parts = h.split("|")
        seqs[(parts[0], parts[1], int(parts[2]))] = s
    rows = []
    for _, r in df.iterrows():
        key = (r.task, r.acc, int(r.pos))
        if key in seqs:
            rows.append((seqs[key], int(r.label), gm.get(r.acc, "NA"), r.acc))
    train = [(s, l) for s, l, g, a in rows if g not in HOLDOUT]
    test = [(s, l, g) for s, l, g, a in rows if g in HOLDOUT]
    print("train", len(train), "test", len(test), flush=True)

    tok = AutoTokenizer.from_pretrained(MODEL)
    base = AutoModelForCausalLM.from_pretrained(MODEL, dtype=torch.bfloat16, device_map={"": "cuda:0"})
    base.gradient_checkpointing_enable()
    if args.init != "base":
        model = PeftModel.from_pretrained(base, f"{ROOT}/{args.init}", is_trainable=True)
    else:
        model = get_peft_model(base, LoraConfig(r=args.r, lora_alpha=2 * args.r, lora_dropout=0.05,
                                                bias="none", target_modules=["q_proj", "k_proj", "v_proj", "o_proj"],
                                                task_type="CAUSAL_LM"))
    model.print_trainable_parameters()
    head = nn.Sequential(nn.LayerNorm(model.config.hidden_size), nn.Linear(model.config.hidden_size, 1)).to("cuda:0")
    lora_params = [p for p in model.parameters() if p.requires_grad]
    opt = torch.optim.AdamW(lora_params, lr=args.lr, weight_decay=0.01)
    opt_h = torch.optim.AdamW(head.parameters(), lr=args.lr_head, weight_decay=0.0)
    params = lora_params + list(head.parameters())
    rng = random.Random(0)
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
            h = out.hidden_states[-1].float()
            pooled = (h * mask.unsqueeze(-1)).sum(1) / mask.sum(1, keepdim=True).clamp(min=1)
            logit = head(pooled).squeeze(-1)
            loss = F.binary_cross_entropy_with_logits(logit, y)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(params, 1.0)
            opt_h.step()
            if step >= args.head_only:
                opt.step()
            opt.zero_grad(); opt_h.zero_grad()
            if step % 100 == 0:
                # 训练集子样本 AUROC，用来区分"学不动"和"过拟合"
                sub = train[:512]
                with torch.no_grad():
                    ids2, mask2, y2 = collate(sub, tok, args.maxlen)
                    ids2, mask2 = ids2.to("cuda:0"), mask2.to("cuda:0")
                    o2 = model(input_ids=ids2, attention_mask=mask2, output_hidden_states=True)
                    h2 = o2.hidden_states[-1].float()
                    p2 = (h2 * mask2.unsqueeze(-1)).sum(1) / mask2.sum(1, keepdim=True).clamp(min=1)
                    s2 = torch.sigmoid(head(p2).squeeze(-1)).cpu().numpy()
                tr_auc = roc_auc_score(y2.numpy(), s2)
                print(f"step {step} loss {loss.item():.4f} train_auc {tr_auc:.3f} "
                      f"{step*args.bs/(time.time()-t0):.1f} win/s", flush=True)
            step += 1
            if step >= args.steps:
                break

    # 评测：按留出属分别算 AUROC
    model.eval()
    scores, labels, gs = [], [], []
    with torch.no_grad():
        for i in range(0, len(test), 32):
            batch = test[i:i + 32]
            ids, mask, _ = collate([(s, l) for s, l, _ in batch], tok, args.maxlen)
            ids, mask = ids.to("cuda:0"), mask.to("cuda:0")
            out = model(input_ids=ids, attention_mask=mask, output_hidden_states=True)
            h = out.hidden_states[-1].float()
            pooled = (h * mask.unsqueeze(-1)).sum(1) / mask.sum(1, keepdim=True).clamp(min=1)
            scores += torch.sigmoid(head(pooled).squeeze(-1)).cpu().tolist()
            labels += [l for _, l, _ in batch]
            gs += [g for _, _, g in batch]
    res = {}
    scores = np.array(scores); labels = np.array(labels); gs = np.array(gs)
    for g in sorted(set(gs)):
        m = gs == g
        if len(np.unique(labels[m])) < 2:
            continue
        res[g] = [float(roc_auc_score(labels[m], scores[m])), int(m.sum())]
    res["_mean"] = [float(np.mean([v[0] for k, v in res.items()])), len(res)]
    res["_min"] = [float(min(v[0] for k, v in res.items())), 0]
    print(json.dumps(res, indent=1), flush=True)
    out_path = f"{ROOT}/results/clf_{args.task}_{args.init}.json"
    json.dump(res, open(out_path, "w"), indent=1)
    print("saved", out_path, flush=True)


if __name__ == "__main__":
    main()
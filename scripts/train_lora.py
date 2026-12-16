#!/usr/bin/env python
"""Genos-m LoRA 继续预训练：边界掩码重建 + 宿主属梯度反转（复制子解耦）。

smoke: python train_lora.py --n_plasmids 200 --steps 30 --bs 4
"""
import argparse, json, os, random, time
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.utils.data import Dataset, DataLoader
from transformers import AutoTokenizer, AutoModelForCausalLM
from peft import LoraConfig, get_peft_model

MODEL = "/path/to/models/models/Genos-m"
ROOT = "/path/to/plasmid_gfm_pilot"


class GRL(torch.autograd.Function):
    @staticmethod
    def forward(ctx, x, lam):
        ctx.lam = lam
        return x.view_as(x)

    @staticmethod
    def backward(ctx, g):
        return -ctx.lam * g, None


def read_fasta(path):
    name, buf = None, []
    for line in open(path):
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(buf).upper()
            name, buf = line[1:].strip(), []
        else:
            buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf).upper()


def load_sites(path):
    feats = json.load(open(path))
    out = {}
    for k, v in feats.items():
        acc = k.replace("ref|", "").strip("|")
        pts = []
        for s, e, key, prod in v:
            try:
                s, e = int(s), int(e)
            except Exception:
                continue
            if s > e:
                s, e = e, s
            if key == "CDS" and 300 < e - s < 20000:
                pts.extend([s, e])
        if pts:
            out[acc] = sorted(set(pts))
    return out


class WinDS(Dataset):
    def __init__(self, seqs, sites, genus2id, maxlen=512, n_per=6, seed=0):
        self.items = []
        rng = random.Random(seed)
        for acc, seq in seqs:
            L = len(seq)
            if L < maxlen + 50:
                continue
            g = genus2id.get(genus_of(acc), 0)
            pts = [p for p in sites.get(acc, []) if maxlen // 2 <= p <= L - maxlen // 2]
            rng.shuffle(pts)
            for p in pts[:n_per]:
                self.items.append((acc, seq, p, g, 1))
            for _ in range(n_per):
                p = rng.randint(maxlen // 2, L - maxlen // 2)
                self.items.append((acc, seq, p, g, 0))

    def __len__(self):
        return len(self.items)

    def __getitem__(self, i):
        acc, seq, p, g, is_b = self.items[i]
        return seq, p, g, is_b


HOST = {}


def genus_of(acc):
    return HOST.get(acc, "NA")


def collate(batch, tok, maxlen, rng):
    ids_list, lab_list, hosts = [], [], []
    for seq, p, g, is_b in batch:
        lo = p - maxlen // 2
        w = seq[lo:lo + maxlen]
        ids = tok(w, add_special_tokens=False)["input_ids"]
        if len(ids) < maxlen:
            continue
        ids = ids[:maxlen]
        labels = [-100] * maxlen
        # 边界窗口：遮蔽边界两侧各 20-30 bp；随机窗口：遮蔽中心 40 bp
        span = rng.randint(20, 30) if is_b else 20
        c = maxlen // 2
        a, b = max(0, c - span), min(maxlen, c + span)
        for j in range(a, b):
            labels[j] = ids[j]
            ids[j] = rng.choice((65, 67, 71, 84))  # A C G T 的字节 id
        ids_list.append(ids); lab_list.append(labels); hosts.append(g)
    return (torch.tensor(ids_list), torch.tensor(lab_list), torch.tensor(hosts))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n_plasmids", type=int, default=0)
    ap.add_argument("--steps", type=int, default=200)
    ap.add_argument("--bs", type=int, default=4)
    ap.add_argument("--accum", type=int, default=4)
    ap.add_argument("--lr", type=float, default=2e-4)
    ap.add_argument("--maxlen", type=int, default=512)
    ap.add_argument("--adv", type=float, default=0.1)
    ap.add_argument("--warm", type=int, default=20)
    ap.add_argument("--out", default=f"{ROOT}/lora_run1")
    ap.add_argument("--save", type=int, default=1)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    torch.manual_seed(args.seed)
    np.random.seed(args.seed)
    random.seed(args.seed)

    # 宿主属标签
    meta = [json.loads(l) for l in open(f"{ROOT}/data2/meta_plasmids.jsonl")]
    genera = {}
    for d in meta:
        hd = d.get("header", "").split()
        g = hd[1] if len(hd) > 1 else "NA"
        HOST[d["accession"]] = g
        genera[g] = genera.get(g, 0) + 1
    keep = [g for g, c in sorted(genera.items(), key=lambda x: -x[1]) if c >= 20][:20]
    genus2id = {g: i for i, g in enumerate(keep)}
    print("genera", len(genus2id), flush=True)

    seqs = list(read_fasta(f"{ROOT}/data2/plasmids.fasta"))
    random.Random(args.seed).shuffle(seqs)
    if args.n_plasmids:
        seqs = seqs[:args.n_plasmids]
    sites = load_sites(f"{ROOT}/data2/features/features2.json")
    print("plasmids", len(seqs), "annotated", len(sites), flush=True)

    tok = AutoTokenizer.from_pretrained(MODEL)
    model = AutoModelForCausalLM.from_pretrained(MODEL, dtype=torch.bfloat16, device_map={"": "cuda:0"})
    model.gradient_checkpointing_enable()
    cfg = LoraConfig(r=16, lora_alpha=32, lora_dropout=0.05, bias="none",
                     target_modules=["q_proj", "k_proj", "v_proj", "o_proj"], task_type="CAUSAL_LM")
    model = get_peft_model(model, cfg)
    model.print_trainable_parameters()

    hidden = model.config.hidden_size
    adv_head = nn.Sequential(nn.Linear(hidden, 128), nn.GELU(), nn.Linear(128, len(genus2id))).to("cuda:0")
    params = [p for p in model.parameters() if p.requires_grad] + list(adv_head.parameters())
    opt = torch.optim.AdamW(params, lr=args.lr, weight_decay=0.01)

    ds = WinDS(seqs, sites, genus2id, maxlen=args.maxlen, n_per=6, seed=args.seed)
    print("windows", len(ds), flush=True)
    rng = random.Random(args.seed + 1)
    dl = DataLoader(ds, batch_size=args.bs, shuffle=True, num_workers=2, collate_fn=lambda b: collate(b, tok, args.maxlen, rng))

    model.train()
    t0 = time.time()
    step, seen, lm_acc, adv_acc = 0, 0, [], []
    opt.zero_grad()
    for epoch in range(100):
        for ids, labels, hosts in dl:
            ids, labels, hosts = ids.to("cuda:0"), labels.to("cuda:0"), hosts.to("cuda:0")
            out = model(input_ids=ids, labels=labels, output_hidden_states=True)
            lm = out.loss
            h = out.hidden_states[-1].float()
            pooled = h.mean(1)
            lam = args.adv * min(1.0, step / max(1, args.warm))
            logits = adv_head(GRL.apply(pooled, lam))
            adv = F.cross_entropy(logits, hosts)
            loss = (lm + lam * adv) / args.accum
            loss.backward()
            seen += ids.shape[0]
            if (step + 1) % args.accum == 0:
                torch.nn.utils.clip_grad_norm_(params, 1.0)
                opt.step()
                opt.zero_grad()
            if step % 5 == 0:
                lm_acc.append(lm.item()); adv_acc.append(adv.item())
                print(f"step {step} lm {lm.item():.4f} adv {adv.item():.3f} lam {lam:.3f} "
                      f"{seen/(time.time()-t0):.1f} win/s mem {torch.cuda.max_memory_allocated()/2**30:.1f}G", flush=True)
            step += 1
            if args.save and step % 2000 == 0:
                os.makedirs(args.out, exist_ok=True)
                model.save_pretrained(args.out)
                torch.save(adv_head.state_dict(), f"{args.out}/adv_head.pt")
                print("checkpoint", step, flush=True)
            if step >= args.steps:
                break
        if step >= args.steps:
            break

    if args.save:
        os.makedirs(args.out, exist_ok=True)
        model.save_pretrained(args.out)
        torch.save(adv_head.state_dict(), f"{args.out}/adv_head.pt")
        print("saved", args.out, flush=True)
    print("done", time.time() - t0, flush=True)


if __name__ == "__main__":
    main()
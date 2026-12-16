#!/usr/bin/env python
"""Genos-m LoRA 继续预训练 v2：边界优先掩码重建 + 宿主属梯度反转。

v2 相对 v1 的改动：
1. 边界窗口按 移动元件 50% / 抗性基因 30% / 普通 CDS 20% 采样（v1 只用了普通 CDS 边界）；
2. 遮蔽跨度 30-50 bp（v1 是 20-30 bp）；
3. LoRA r=32、lr 1e-4；对抗头独立优化器 lr 5e-4、λ=1.0（v1 共用一个优化器，对抗头直接赢到 0，梯度反转没起作用）。

smoke: python train_lora.py --n_plasmids 200 --steps 20 --bs 4 --accum 2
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

ARG_KW = ("beta-lactamase", "aminoglycoside", "tetracycline", "macrolide", "quinolone",
          "sulfonamide", "chloramphenicol", "vancomycin", "colistin", "fosfomycin",
          "trimethoprim", "streptomycin", "kanamycin", "gentamicin", "erythromycin",
          "beta-lactam", "bla", "aac", "aph", "aad", "sul", "dfr", "cat", "qnr", "mph",
          "mef", "erm", "tet", "oxa", "kpc", "ndm", "ctx-m", "tem-", "shv", "van",
          "mcr", "fos", "aar", "rmt", "ant(", "lnu", "vga", "optr", "pbp")
MOB_KW = ("transposase", "integrase", "relaxase", "mobc", "moba", "mobl", "mobq", "tral",
          "trb", "conjugal", "resolvase", "recombinase", "is element", "insertion sequence")

HOST = {}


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
        d = {"mob": [], "arg": [], "cds": []}
        for s, e, key, prod in v:
            try:
                s, e = int(s), int(e)
            except Exception:
                continue
            if key != "CDS" or not (300 < e - s < 20000):
                continue
            p = (prod or "").lower()
            tgt = "mob" if any(x in p for x in MOB_KW) else ("arg" if any(x in p for x in ARG_KW) else "cds")
            d[tgt].extend([s, e])
        if d["cds"] or d["mob"] or d["arg"]:
            out[acc] = d
    return out


class WinDS(Dataset):
    def __init__(self, seqs, sites, genus2id, maxlen=512, n_per=8, seed=0):
        self.items = []
        rng = random.Random(seed)
        for acc, seq in seqs:
            L = len(seq)
            if L < maxlen + 50:
                continue
            g = genus2id.get(HOST.get(acc, "NA"), 0)
            d = sites.get(acc, {"mob": [], "arg": [], "cds": []})
            picks = []
            for key, n in (("mob", 4), ("arg", 3), ("cds", 3)):
                pts = [p for p in d[key] if maxlen // 2 <= p <= L - maxlen // 2]
                rng.shuffle(pts)
                picks += pts[:n]
            for p in picks[:n_per]:
                self.items.append((seq, p, g, 1))
            for _ in range(n_per):
                self.items.append((seq, rng.randint(maxlen // 2, L - maxlen // 2), g, 0))

    def __len__(self):
        return len(self.items)

    def __getitem__(self, i):
        return self.items[i]


def collate(batch, tok, maxlen, rng):
    ids_list, lab_list, hosts = [], [], []
    for seq, p, g, is_b in batch:
        lo = p - maxlen // 2
        ids = tok(seq[lo:lo + maxlen], add_special_tokens=False)["input_ids"][:maxlen]
        if len(ids) < maxlen:
            continue
        labels = [-100] * maxlen
        span = rng.randint(30, 50) if is_b else 25
        c = maxlen // 2
        a, b = max(0, c - span), min(maxlen, c + span)
        for j in range(a, b):
            labels[j] = ids[j]
            ids[j] = rng.choice((65, 67, 71, 84))
        ids_list.append(ids); lab_list.append(labels); hosts.append(g)
    return torch.tensor(ids_list), torch.tensor(lab_list), torch.tensor(hosts)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n_plasmids", type=int, default=0)
    ap.add_argument("--steps", type=int, default=12000)
    ap.add_argument("--bs", type=int, default=4)
    ap.add_argument("--accum", type=int, default=8)
    ap.add_argument("--lr", type=float, default=1e-4)
    ap.add_argument("--lr_head", type=float, default=5e-4)
    ap.add_argument("--maxlen", type=int, default=512)
    ap.add_argument("--adv", type=float, default=1.0)
    ap.add_argument("--warm", type=int, default=200)
    ap.add_argument("--r", type=int, default=32)
    ap.add_argument("--out", default=f"{ROOT}/lora_run2")
    ap.add_argument("--save", type=int, default=1)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    torch.manual_seed(args.seed)
    np.random.seed(args.seed)
    random.seed(args.seed)

    for line in open(f"{ROOT}/data2/meta_plasmids.jsonl"):
        d = json.loads(line)
        hd = d.get("header", "").split()
        HOST[d["accession"]] = hd[1] if len(hd) > 1 else "NA"
    cnt = {}
    for g in HOST.values():
        cnt[g] = cnt.get(g, 0) + 1
    keep = [g for g, c in sorted(cnt.items(), key=lambda x: -x[1]) if c >= 20][:20]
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
    cfg = LoraConfig(r=args.r, lora_alpha=2 * args.r, lora_dropout=0.05, bias="none",
                     target_modules=["q_proj", "k_proj", "v_proj", "o_proj"], task_type="CAUSAL_LM")
    model = get_peft_model(model, cfg)
    model.print_trainable_parameters()

    adv_head = nn.Sequential(nn.Linear(model.config.hidden_size, 64), nn.GELU(),
                             nn.Linear(64, len(genus2id))).to("cuda:0")
    lora_params = [p for p in model.parameters() if p.requires_grad]
    opt = torch.optim.AdamW(lora_params, lr=args.lr, weight_decay=0.01)
    opt_h = torch.optim.AdamW(adv_head.parameters(), lr=args.lr_head, weight_decay=0.0)

    ds = WinDS(seqs, sites, genus2id, maxlen=args.maxlen, n_per=8, seed=args.seed)
    print("windows", len(ds), flush=True)
    rng = random.Random(args.seed + 1)
    dl = DataLoader(ds, batch_size=args.bs, shuffle=True, num_workers=2,
                    collate_fn=lambda b: collate(b, tok, args.maxlen, rng))

    model.train()
    t0 = time.time()
    step, seen = 0, 0
    opt.zero_grad(); opt_h.zero_grad()
    for epoch in range(100):
        for ids, labels, hosts in dl:
            ids, labels, hosts = ids.to("cuda:0"), labels.to("cuda:0"), hosts.to("cuda:0")
            out = model(input_ids=ids, labels=labels, output_hidden_states=True)
            lm = out.loss
            pooled = out.hidden_states[-1].float().mean(1)
            lam = args.adv * min(1.0, step / max(1, args.warm))
            adv = F.cross_entropy(adv_head(GRL.apply(pooled, lam)), hosts)
            ((lm + lam * adv) / args.accum).backward()
            seen += ids.shape[0]
            if (step + 1) % args.accum == 0:
                torch.nn.utils.clip_grad_norm_(lora_params, 1.0)
                opt.step(); opt_h.step()
                opt.zero_grad(); opt_h.zero_grad()
            if step % 5 == 0:
                print(f"step {step} lm {lm.item():.4f} adv {adv.item():.3f} lam {lam:.2f} "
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
    print("done %.0f s" % (time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
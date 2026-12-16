#!/usr/bin/env python
"""v3：抗性盒语义目标（ARG 家族分类 + 家族对比学习）+ 边界掩码重建。

相对 v2 的改动：
- 去掉已证明无效的宿主对抗项；
- 新增 ARG 家族分类头（12 族）与 SupCon 家族对比损失；
- 采样改为 ARG 内部窗口 50% / 移动元件边界 30% / 随机 20%，保证每个 batch 内有同族正例；
- bs 8、15,000 步。

smoke: python train_lora_v3.py --n_plasmids 200 --steps 20 --bs 8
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

FAMILIES = {
    "beta-lactam": ("beta-lactam", "bla", "oxa", "kpc", "ndm", "ctx-m", "tem-", "shv", "pbp", "ampc"),
    "aminoglycoside": ("aminoglycoside", "aac", "aph", "aad", "ant(", "rmt", "str"),
    "tetracycline": ("tetracycline", "tet(", "teta", "tetm", "tetr"),
    "macrolide": ("macrolide", "erm", "mph", "mef", "lnu", "vga"),
    "quinolone": ("quinolone", "qnr", "optr"),
    "sulfonamide": ("sulfonamide", "sul"),
    "trimethoprim": ("trimethoprim", "dfr"),
    "chloramphenicol": ("chloramphenicol", "cat"),
    "vancomycin": ("vancomycin", "van"),
    "colistin": ("colistin", "mcr"),
    "fosfomycin": ("fosfomycin", "fos"),
    "rifampicin": ("rifampicin", "aar"),
}
MOB_KW = ("transposase", "integrase", "relaxase", "mobc", "moba", "mobl", "mobq", "tral",
          "trb", "conjugal", "resolvase", "recombinase", "is element", "insertion sequence")


def family_of(prod):
    p = (prod or "").lower()
    for fam, kws in FAMILIES.items():
        if any(k in p for k in kws):
            return fam
    return None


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
        d = {"arg": [], "mob": [], "cds": []}
        for s, e, key, prod in v:
            try:
                s, e = int(s), int(e)
            except Exception:
                continue
            if key != "CDS" or not (300 < e - s < 20000):
                continue
            fam = family_of(prod)
            p = (prod or "").lower()
            if fam:
                d["arg"].append((s, e, fam))
            elif any(x in p for x in MOB_KW):
                d["mob"].extend([s, e])
            else:
                d["cds"].extend([s, e])
        if d["arg"] or d["mob"] or d["cds"]:
            out[acc] = d
    return out


class WinDS(Dataset):
    def __init__(self, seqs, sites, fam2id, maxlen=512, seed=0):
        self.items = []
        rng = random.Random(seed)
        for acc, seq in seqs:
            L = len(seq)
            if L < maxlen + 50:
                continue
            d = sites.get(acc, {"arg": [], "mob": [], "cds": []})
            args = [(s + e) // 2 for s, e, _ in d["arg"] if maxlen // 2 < (s + e) // 2 < L - maxlen // 2]
            fams = [fam2id.get(f, -100) for s, e, f in d["arg"] if maxlen // 2 < (s + e) // 2 < L - maxlen // 2]
            mobs = [p for p in d["mob"] if maxlen // 2 < p < L - maxlen // 2]
            rng.shuffle(mobs)
            for p, fam in list(zip(args, fams))[:6]:
                for _ in range(3):          # 过采样 ARG 窗口，保证每个 batch 有同族正例
                    self.items.append((seq, p, 2, fam))
            for p in mobs[:4]:
                self.items.append((seq, p, 1, -100))
            for _ in range(4):
                self.items.append((seq, rng.randint(maxlen // 2, L - maxlen // 2), 0, -100))

    def __len__(self):
        return len(self.items)

    def __getitem__(self, i):
        return self.items[i]


def collate(batch, tok, maxlen, rng):
    ids_l, lab_l, fam_l = [], [], []
    for seq, p, kind, fam in batch:
        lo = p - maxlen // 2
        ids = tok(seq[lo:lo + maxlen], add_special_tokens=False)["input_ids"][:maxlen]
        if len(ids) < maxlen:
            continue
        labels = [-100] * maxlen
        if kind == 2:      # ARG 内部：只遮中心 30-40bp，保留盒内上下文
            span = rng.randint(15, 20)
        elif kind == 1:    # 移动元件边界：两侧各 30-50bp
            span = rng.randint(30, 50)
        else:
            span = 25
        c = maxlen // 2
        a, b = max(0, c - span), min(maxlen, c + span)
        for j in range(a, b):
            labels[j] = ids[j]
            ids[j] = rng.choice((65, 67, 71, 84))
        ids_l.append(ids); lab_l.append(labels); fam_l.append(fam)
    return (torch.tensor(ids_l), torch.tensor(lab_l), torch.tensor(fam_l))


def supcon(z, y, tau=0.1):
    """z: [B,D] L2-normalized; y: [B] family id (-100 for none)."""
    B = z.shape[0]
    sim = z @ z.t() / tau
    sim = sim - sim.max(dim=1, keepdim=True).values.detach()
    exp = torch.exp(sim)
    valid = y >= 0
    if valid.sum() < 2:
        return torch.tensor(0.0, device=z.device)
    pos = (y[:, None] == y[None, :]) & valid[:, None] & valid[None, :]
    pos.fill_diagonal_(False)
    self_m = torch.eye(B, dtype=torch.bool, device=z.device)
    denom = exp.masked_fill(self_m, 0).sum(1)
    numer = (exp * pos).sum(1)
    loss = -torch.log(numer.clamp(min=1e-8) / denom.clamp(min=1e-8))
    return (loss * pos.any(1)).sum() / pos.any(1).sum().clamp(min=1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n_plasmids", type=int, default=0)
    ap.add_argument("--steps", type=int, default=15000)
    ap.add_argument("--bs", type=int, default=8)
    ap.add_argument("--accum", type=int, default=4)
    ap.add_argument("--lr", type=float, default=1e-4)
    ap.add_argument("--maxlen", type=int, default=512)
    ap.add_argument("--w_fam", type=float, default=0.3)
    ap.add_argument("--w_con", type=float, default=0.1)
    ap.add_argument("--r", type=int, default=32)
    ap.add_argument("--out", default=f"{ROOT}/lora_run3")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--exclude_genera", default="", help="逗号分隔的宿主属名，只从训练语料中剔除这些属的质粒")
    ap.add_argument("--random_subset_n", type=int, default=0, help="注释/属过滤后固定随机抽取 N 条质粒（语料等量对照）")
    ap.add_argument("--random_subset_seed", type=int, default=42)
    args = ap.parse_args()

    torch.manual_seed(args.seed)
    np.random.seed(args.seed)
    random.seed(args.seed)

    fam2id = {f: i for i, f in enumerate(FAMILIES)}
    seqs = list(read_fasta(f"{ROOT}/data2/plasmids.fasta"))
    random.Random(args.seed).shuffle(seqs)
    if args.n_plasmids:
        seqs = seqs[:args.n_plasmids]
    sites = load_sites(f"{ROOT}/data2/features/features2.json")
    seqs = [(a.split()[0], s) for a, s in seqs if a.split()[0] in sites]
    if args.exclude_genera:
        ex = set(x.strip() for x in args.exclude_genera.split(",") if x.strip())
        acc2g = {}
        for line in open(f"{ROOT}/data2/meta_plasmids.jsonl"):
            d = json.loads(line)
            hd = d.get("header", "").split()
            acc2g[d["accession"]] = hd[1] if len(hd) > 1 else "NA"
        before = len(seqs)
        seqs = [(a, s) for a, s in seqs if acc2g.get(a) not in ex]
        print("genus-filtered", before, "->", len(seqs), "excluded", sorted(ex), flush=True)
    if args.random_subset_n:
        r = random.Random(args.random_subset_seed)
        r.shuffle(seqs)
        seqs = seqs[:args.random_subset_n]
        with open(f"{ROOT}/data2/control_subset_seed{args.random_subset_seed}.txt", "w") as f:
            for acc, _ in seqs:
                f.write(acc + "\n")
        print("random-subset", args.random_subset_seed, "->", len(seqs), flush=True)
    if args.n_plasmids:
        seqs = seqs[:args.n_plasmids]
    print("plasmids", len(seqs), "annotated", len(sites), flush=True)

    tok = AutoTokenizer.from_pretrained(MODEL)
    model = AutoModelForCausalLM.from_pretrained(MODEL, dtype=torch.bfloat16, device_map={"": "cuda:0"})
    model.gradient_checkpointing_enable()
    model = get_peft_model(model, LoraConfig(r=args.r, lora_alpha=2 * args.r, lora_dropout=0.05,
                                             bias="none", target_modules=["q_proj", "k_proj", "v_proj", "o_proj"],
                                             task_type="CAUSAL_LM"))
    model.print_trainable_parameters()
    H = model.config.hidden_size
    fam_head = nn.Sequential(nn.LayerNorm(H), nn.Linear(H, len(FAMILIES))).to("cuda:0")
    proj = nn.Sequential(nn.LayerNorm(H), nn.Linear(H, 128)).to("cuda:0")
    lora_params = [p for p in model.parameters() if p.requires_grad]
    opt = torch.optim.AdamW(lora_params, lr=args.lr, weight_decay=0.01)
    opt_h = torch.optim.AdamW(list(fam_head.parameters()) + list(proj.parameters()), lr=1e-3, weight_decay=0.0)

    ds = WinDS(seqs, sites, fam2id, maxlen=args.maxlen, seed=args.seed)
    print("windows", len(ds), flush=True)
    rng = random.Random(args.seed + 1)
    dl = DataLoader(ds, batch_size=args.bs, shuffle=True, num_workers=2,
                    collate_fn=lambda b: collate(b, tok, args.maxlen, rng))

    model.train()
    t0 = time.time()
    step, seen = 0, 0
    opt.zero_grad(); opt_h.zero_grad()
    for epoch in range(100):
        for ids, labels, fams in dl:
            ids, labels, fams = ids.to("cuda:0"), labels.to("cuda:0"), fams.to("cuda:0")
            out = model(input_ids=ids, labels=labels, output_hidden_states=True)
            lm = out.loss
            pooled = out.hidden_states[-1].float().mean(1)
            fl = fam_head(pooled)
            valid = fams >= 0
            fam_loss = F.cross_entropy(fl[valid], fams[valid]) if valid.sum() > 0 else torch.tensor(0.0, device="cuda:0")
            con = supcon(F.normalize(proj(pooled), dim=-1), fams)
            loss = lm + args.w_fam * fam_loss + args.w_con * con
            (loss / args.accum).backward()
            seen += ids.shape[0]
            if (step + 1) % args.accum == 0:
                torch.nn.utils.clip_grad_norm_(lora_params, 1.0)
                opt.step(); opt_h.step()
                opt.zero_grad(); opt_h.zero_grad()
            if step % 10 == 0:
                print(f"step {step} lm {lm.item():.4f} fam {float(fam_loss):.4f} con {float(con):.4f} "
                      f"arg_frac {float(valid.float().mean()):.2f} {seen/(time.time()-t0):.1f} win/s "
                      f"mem {torch.cuda.max_memory_allocated()/2**30:.1f}G", flush=True)
            step += 1
            if step % 2500 == 0:
                os.makedirs(args.out, exist_ok=True)
                model.save_pretrained(args.out)
                print("checkpoint", step, flush=True)
            if step >= args.steps:
                break
        if step >= args.steps:
            break

    os.makedirs(args.out, exist_ok=True)
    model.save_pretrained(args.out)
    print("saved", args.out, "%.0f s" % (time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
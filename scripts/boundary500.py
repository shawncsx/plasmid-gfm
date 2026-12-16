#!/usr/bin/env python
"""500bp 粒度边界检验：距离随"跨边界偏移量"的变化曲线。"""
import json, random
import numpy as np
import torch
from transformers import AutoTokenizer, AutoModelForCausalLM

MODEL = "/path/to/models/models/Genos-m"
ROOT = "/path/to/plasmid_gfm_pilot"
W = 500
OFFSETS = [0, 250, 500, 1000, 2000]
BATCH = 64
N_BOUND = 8
N_RAND = 8
LAYERS = (6, 12)
N_PLASMID = 250


def read_fasta(path):
    name, buf = None, []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf).upper()
                name, buf = line[1:].strip(), []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf).upper()


def norm_feats(raw):
    out = {}
    for k, v in raw.items():
        acc = k.replace("ref|", "").strip("|")
        fl = []
        for s, e, key, prod in v:
            try:
                s, e = int(s), int(e)
            except Exception:
                continue
            if s > e:
                s, e = e, s
            if key == "gene":
                continue
            fl.append((s, e, key, prod))
        out[acc] = fl
    return out


def points(seq, feats, rng):
    L = len(seq)
    is_pts, cds_pts = [], []
    for s, e, key, prod in feats:
        p = prod.lower()
        for pos in (s - 1, e):
            if 2500 <= pos <= L - 2500:
                if "transposase" in p or "integrase" in p:
                    is_pts.append(pos)
                elif key in ("CDS", "tRNA", "rRNA"):
                    cds_pts.append(pos)
    rng.shuffle(is_pts); rng.shuffle(cds_pts)
    b = (is_pts[:N_BOUND] if is_pts else cds_pts[:N_BOUND])
    r = [rng.randint(2500, L - 2500 - 1) for _ in range(N_RAND)]
    return b, r


def embed(model, tok, seqs):
    out = {l: [] for l in LAYERS}
    with torch.no_grad():
        for i in range(0, len(seqs), BATCH):
            enc = tok(seqs[i:i + BATCH], return_tensors="pt", padding=True, truncation=True, max_length=W + 8)
            enc = {k: v.to("cuda:0") for k, v in enc.items()}
            o = model(**enc, output_hidden_states=True)
            m = enc["attention_mask"].unsqueeze(-1).to(torch.float32)
            for l in LAYERS:
                h = o.hidden_states[l].to(torch.float32)
                out[l].append(((h * m).sum(1) / m.sum(1).clamp(min=1)).cpu().numpy())
    return {l: np.concatenate(v, 0) for l, v in out.items()}


def main():
    feats = norm_feats(json.load(open(f"{ROOT}/data2/features/features.json")))
    rng = random.Random(0)
    left, right, meta = [], [], []
    used = 0
    for head, seq in read_fasta(f"{ROOT}/data2/plasmids.fasta"):
        acc = head.split()[0]
        if acc not in feats:
            continue
        b, r = points(seq, feats[acc], rng)
        for kind, pts in (("boundary", b), ("random", r)):
            for p in pts:
                for d in OFFSETS:
                    ls, le = p - d - W, p - d
                    rs, re = p + d, p + d + W
                    if ls < 0 or re > len(seq):
                        continue
                    left.append(seq[ls:le]); right.append(seq[rs:re])
                    meta.append({"acc": acc, "pos": p, "kind": kind, "d": d})
        used += 1
        if used >= N_PLASMID:
            break
    print("plasmids", used, "pairs", len(meta), flush=True)

    tok = AutoTokenizer.from_pretrained(MODEL)
    model = AutoModelForCausalLM.from_pretrained(MODEL, dtype=torch.bfloat16, device_map={"": "cuda:0"})
    model.eval()
    el = embed(model, tok, left); er = embed(model, tok, right)
    print("embedded", flush=True)

    kinds = np.array([m["kind"] for m in meta])
    ds = np.array([m["d"] for m in meta])
    accs = np.array([m["acc"] for m in meta])
    res = {"n_pairs": len(meta), "n_plasmids": used, "per_layer": {}}
    for l in LAYERS:
        a = el[l]; b = er[l]
        a = a / (np.linalg.norm(a, axis=1, keepdims=True) + 1e-8)
        b = b / (np.linalg.norm(b, axis=1, keepdims=True) + 1e-8)
        dist = 1 - (a * b).sum(1)
        table = {}
        for d in OFFSETS:
            row = {}
            for k in ("boundary", "random"):
                m = (kinds == k) & (ds == d)
                row[k] = float(dist[m].mean())
            row["ratio"] = row["boundary"] / max(row["random"], 1e-9)
            table[str(d)] = {kk: round(vv, 5) for kk, vv in row.items()}
        # 质粒内配对差（d=0）
        paired = []
        for acc in set(accs):
            mb = (kinds == "boundary") & (ds == 0) & (accs == acc)
            mr = (kinds == "random") & (ds == 0) & (accs == acc)
            if mb.sum() and mr.sum():
                paired.append(dist[mb].mean() - dist[mr].mean())
        res["per_layer"][f"L{l}"] = {"by_offset": table,
                                     "paired_delta_d0": float(np.mean(paired)) if paired else None,
                                     "paired_pos_frac": float(np.mean(np.array(paired) > 0)) if paired else None,
                                     "n_paired": len(paired)}
        print(f"L{l}", json.dumps(res["per_layer"][f"L{l}"], ensure_ascii=False), flush=True)
    json.dump(res, open(f"{ROOT}/results/boundary500.json", "w"), indent=2)


if __name__ == "__main__":
    main()
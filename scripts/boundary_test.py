#!/usr/bin/env python
"""边界跳变检验：同一质粒上，左右各 2.5kb 窗口的表示距离，
在注释边界处是否显著大于随机断点。"""
import json, os, random, sys
import numpy as np
import torch
from transformers import AutoTokenizer, AutoModelForCausalLM

MODEL = "/path/to/models/models/Genos-m"
ROOT = "/path/to/plasmid_gfm_pilot"
HALF = 2500
BATCH = 32
N_BOUND = 12
N_RAND = 12
LAYERS = (6, 12)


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


def build_points(seq, feats, rng):
    L = len(seq)
    is_pts, cds_pts = [], []
    for s, e, key, prod in feats:
        p = prod.lower()
        for pos in (s - 1, e):
            if HALF <= pos <= L - HALF:
                if "transposase" in p or p.startswith("is") or "integrase" in p:
                    is_pts.append(pos)
                elif key in ("CDS", "tRNA", "rRNA"):
                    cds_pts.append(pos)
    rng.shuffle(is_pts); rng.shuffle(cds_pts)
    b = is_pts[:N_BOUND] if is_pts else cds_pts[:N_BOUND]
    rand = [rng.randint(HALF, L - HALF - 1) for _ in range(N_RAND)]
    return b, rand


def embed(model, tok, seqs):
    out = {l: [] for l in LAYERS}
    with torch.no_grad():
        for i in range(0, len(seqs), BATCH):
            enc = tok(seqs[i:i + BATCH], return_tensors="pt", padding=True, truncation=True, max_length=HALF + 16)
            enc = {k: v.to("cuda:0") for k, v in enc.items()}
            o = model(**enc, output_hidden_states=True)
            mask = enc["attention_mask"].unsqueeze(-1).to(torch.float32)
            for l in LAYERS:
                h = o.hidden_states[l].to(torch.float32)
                out[l].append(((h * mask).sum(1) / mask.sum(1).clamp(min=1)).cpu().numpy())
    return {l: np.concatenate(v, 0) for l, v in out.items()}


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


def main():
    feats = norm_feats(json.load(open(f"{ROOT}/data2/features/features.json")))
    rng = random.Random(0)
    left, right, meta = [], [], []
    for head, seq in read_fasta(f"{ROOT}/data2/plasmids.fasta"):
        acc = head.split()[0]
        if acc not in feats:
            continue
        b, r = build_points(seq, feats[acc], rng)
        for kind, pts in (("boundary", b), ("random", r)):
            for p in pts:
                left.append(seq[p - HALF:p])
                right.append(seq[p:p + HALF])
                meta.append({"acc": acc, "pos": p, "kind": kind})
    print("pairs", len(meta), flush=True)

    tok = AutoTokenizer.from_pretrained(MODEL)
    model = AutoModelForCausalLM.from_pretrained(MODEL, dtype=torch.bfloat16, device_map={"": "cuda:0"})
    model.eval()
    print("model ready", flush=True)
    el = embed(model, tok, left)
    er = embed(model, tok, right)

    res = {"n_pairs": len(meta), "per_layer": {}}
    kinds = np.array([m["kind"] for m in meta])
    for l in LAYERS:
        a, b = el[l], er[l]
        a = a / (np.linalg.norm(a, axis=1, keepdims=True) + 1e-8)
        b = b / (np.linalg.norm(b, axis=1, keepdims=True) + 1e-8)
        d = 1 - (a * b).sum(1)
        # 每个质粒内部先取均值，避免长质粒主导
        df = {}
        for k in ("boundary", "random"):
            m = kinds == k
            df[k] = {"mean": float(d[m].mean()), "median": float(np.median(d[m])), "n": int(m.sum())}
        # 质粒内配对差
        accs = sorted(set(m["acc"] for m in meta))
        deltas = []
        for acc in accs:
            mb = (kinds == "boundary") & np.array([m["acc"] == acc for m in meta])
            mr = (kinds == "random") & np.array([m["acc"] == acc for m in meta])
            if mb.sum() and mr.sum():
                deltas.append(d[mb].mean() - d[mr].mean())
        res["per_layer"][f"L{l}"] = {"groups": df,
                                     "within_plasmid_delta_mean": float(np.mean(deltas)) if deltas else None,
                                     "within_plasmid_delta_pos_frac": float(np.mean(np.array(deltas) > 0)) if deltas else None,
                                     "n_plasmids": len(deltas)}
        print(f"L{l}", json.dumps(res["per_layer"][f"L{l}"], ensure_ascii=False), flush=True)
    json.dump(res, open(f"{ROOT}/results/boundary_test.json", "w"), indent=2)


if __name__ == "__main__":
    main()
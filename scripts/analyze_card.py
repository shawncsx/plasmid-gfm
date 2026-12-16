#!/usr/bin/env python
"""第二独立标注源（CARD 蛋白同源模型）一致性分析（2kb, 27/7）。

读 CARD blastx 命中 + GenBank features + t2w/t3w 窗口 + 已有嵌入，
1) 统计每个属 keyword 标注阳性的 CARD 确认率；
2) 在 CARD-确认子集上重算 per-genus AUROC（frozen / v4 / v4-filt）。
用法: python analyze_card.py <hits.tsv>
"""
import json
import sys
from collections import defaultdict

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ROOT = "/path/to/plasmid_gfm_pilot"
HOLD = ["Klebsiella", "Staphylococcus", "Enterococcus", "Levilactobacillus",
        "Acinetobacter", "Escherichia", "Borreliella"]
ARG_KW = ("beta-lactamase", "aminoglycoside", "tetracycline", "macrolide", "quinolone",
          "sulfonamide", "chloramphenicol", "vancomycin", "colistin", "fosfomycin",
          "trimethoprim", "streptomycin", "kanamycin", "gentamicin", "erythromycin",
          "beta-lactam", "bla", "aac", "aph", "aad", "sul", "dfr", "cat", "qnr", "mph",
          "mef", "erm", "tet", "oxa", "kpc", "ndm", "ctx-m", "tem-", "shv", "van",
          "mcr", "fos", "aar", "rmt", "ant(", "aph(", "lnu", "vga", "optr", "pbp")
MOB_KW = ("transposase", "integrase", "relaxase", "mobc", "moba", "mobl", "mobq", "tral",
          "trb", "conjugal", "resolvase", "recombinase", "is element", "insertion sequence")


def is_arg(p):
    p = (p or "").lower()
    return any(k in p for k in ARG_KW) and not any(k in p for k in MOB_KW)


def is_mob(p):
    p = (p or "").lower()
    return any(k in p for k in MOB_KW)


def merge(iv):
    iv = sorted(iv)
    out = []
    for s, e in iv:
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def cov(u, s, e):
    if e <= s:
        return 0.0
    tot = 0
    for a, b in u:
        lo, hi = max(a, s), min(b, e)
        if hi > lo:
            tot += hi - lo
    return tot / (e - s)


def load_hits(path, pid_min=40.0, aln_min=30, ev_max=1e-5):
    hits = defaultdict(list)
    n = 0
    for line in open(path):
        c = line.rstrip("\n").split("\t")
        if len(c) < 11:
            continue
        q = c[0]
        try:
            pid = float(c[2]); aln = float(c[3]); qs = int(c[4]); qe = int(c[5])
            ev = float(c[8])
        except ValueError:
            continue
        if ev > ev_max or pid < pid_min or aln < aln_min:
            continue
        lo, hi = min(qs, qe), max(qs, qe)
        hits[q].append((lo, hi))
        n += 1
    print("hits kept", n, "plasmids with hits", len(hits), flush=True)
    return {k: merge(v) for k, v in hits.items()}


def genus_map():
    g = {}
    for line in open(f"{ROOT}/data2/meta_plasmids.jsonl"):
        d = json.loads(line)
        hd = d.get("header", "").split()
        g[d["accession"]] = hd[1] if len(hd) > 1 else "NA"
    return g


def concordance(task_tag, hits, feats, gm, pos_thr=0.5, neg_thr=0.1):
    df = pd.read_csv(f"{ROOT}/data2/{task_tag}.tsv", sep="\t")
    df["genus"] = df.acc.map(gm).fillna("NA")
    # 每个窗口对应 CDS -> CARD 覆盖
    covs, matched = [], []
    for _, r in df.iterrows():
        acc, pos, lab = r.acc, int(r.pos), int(r.label)
        fl = feats.get(acc, [])
        cands = []
        for s, e, k, p in fl:
            if k != "CDS" or not (300 < e - s < 20000):
                continue
            if lab == 1 and not is_arg(p):
                continue
            if lab == 0 and (is_arg(p) or is_mob(p)):
                continue
            if task_tag == "t2w":
                ok = (s + e) // 2 == pos
            else:
                ok = (s == pos or e == pos)
            if ok:
                cands.append((s, e))
        if not cands:
            covs.append(np.nan); matched.append(False); continue
        u = hits.get(acc, [])
        covs.append(max(cov(u, s, e) for s, e in cands)); matched.append(True)
    df["card_cov"] = covs
    df["matched"] = matched
    if task_tag == "t2w":
        df["conc"] = np.where(df.label == 1, df.card_cov >= pos_thr, df.card_cov <= neg_thr)
    else:
        df["conc"] = np.where(df.label == 1, df.card_cov >= pos_thr, df.card_cov <= neg_thr)
    df.loc[~df.matched, "conc"] = False
    return df


def auc_table(df, models, tag):
    y_all = df.label.values
    g_all = df.genus.values
    out = {"n": int(len(df)), "n_conc": int(df.conc.sum()), "models": {}}
    for mname, emb_path in models.items():
        z = np.load(f"{ROOT}/results/{emb_path}")
        if "L12" not in z.files:
            continue
        X = z["L12"]
        out["models"][mname] = {"orig": {}, "conc": {}}
        tr = ~np.isin(g_all, HOLD)
        clf = make_pipeline(StandardScaler(), LogisticRegression(max_iter=600, solver="lbfgs"))
        clf.fit(X[tr], y_all[tr])
        for g in HOLD:
            m = g_all == g
            if m.sum() > 20 and len(np.unique(y_all[m])) == 2:
                out["models"][mname]["orig"][g] = round(float(roc_auc_score(y_all[m], clf.predict_proba(X[m])[:, 1])), 3)
            mc = m & df.conc.values
            if mc.sum() > 20 and len(np.unique(y_all[mc])) == 2:
                out["models"][mname]["conc"][g] = round(float(roc_auc_score(y_all[mc], clf.predict_proba(X[mc])[:, 1])), 3)
        for sub in ("orig", "conc"):
            v = list(out["models"][mname][sub].values())
            out["models"][mname][sub + "_mean"] = round(float(np.mean(v)), 3) if v else None
            out["models"][mname][sub + "_min"] = round(float(np.min(v)), 3) if v else None
    out["concordance_by_genus"] = {}
    for g in sorted(set(g_all)):
        m = g_all == g
        pos = m & (y_all == 1)
        neg = m & (y_all == 0)
        out["concordance_by_genus"][g] = {
            "n": int(m.sum()),
            "pos_cov_med": round(float(np.nanmedian(df.card_cov.values[pos])), 2) if pos.sum() else None,
            "pos_confirmed": round(float(df.conc.values[pos].mean()), 2) if pos.sum() else None,
            "neg_clean": round(float(df.conc.values[neg].mean()), 2) if neg.sum() else None,
        }
    json.dump(out, open(f"{ROOT}/results/card_concord_{tag}.json", "w"), indent=1)
    print("== " + tag, json.dumps({k: v for k, v in out.items() if k != "concordance_by_genus"}, indent=1), flush=True)
    print("conc_by_genus", json.dumps(out["concordance_by_genus"], indent=1), flush=True)


def main():
    hits = load_hits(sys.argv[1])
    raw = json.load(open(f"{ROOT}/data2/features/features2.json"))
    feats = {}
    for k, v in raw.items():
        acc = k.replace("ref|", "").strip("|")
        fl = []
        for it in v:
            try:
                s, e = int(it[0]), int(it[1])
            except Exception:
                continue
            if s > e:
                s, e = e, s
            fl.append((s, e, it[2], it[3]))
        feats[acc] = fl
    gm = genus_map()
    models = {
        "frozen": {"t2w": "t2w_emb.npz", "t3w": "t3w_emb.npz"},
        "v4": {"t2w": "t2w_emb_lora4.npz", "t3w": "t3w_emb_lora4.npz"},
        "v4filt": {"t2w": "t2w_emb_lora4filt.npz", "t3w": "t3w_emb_lora4filt.npz"},
    }
    for tag in ("t2w", "t3w"):
        df = concordance(tag, hits, feats, gm)
        auc_table(df, {k: v[tag] for k, v in models.items()}, tag)


if __name__ == "__main__":
    main()
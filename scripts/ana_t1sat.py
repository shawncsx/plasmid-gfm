#!/usr/bin/env python
"""T1 2kb 饱和的机制诊断：
1) MGE CDS 与管家 CDS 的长度分布（2kb 窗口能否装下完整元件）；
2) 2kb 窗口内（±1kb）另一条 MGE 边界是否同时出现 vs 管家边界。
"""
import json, numpy as np, pandas as pd
ROOT = "/path/to/plasmid_gfm_pilot"
ARG_KW = ("beta-lactamase", "aminoglycoside", "tetracycline", "macrolide", "quinolone",
          "sulfonamide", "chloramphenicol", "vancomycin", "colistin", "fosfomycin",
          "trimethoprim", "streptomycin", "kanamycin", "gentamicin", "erythromycin",
          "beta-lactam", "bla", "aac", "aph", "aad", "sul", "dfr", "cat", "qnr", "mph",
          "mef", "erm", "tet", "oxa", "kpc", "ndm", "ctx-m", "tem-", "shv", "van",
          "mcr", "fos", "aar", "rmt", "ant(", "aph(", "lnu", "vga", "optr", "pbp")
MOB_KW = ("transposase", "integrase", "relaxase", "mobc", "moba", "mobl", "mobq", "tral",
          "trb", "conjugal", "resolvase", "recombinase", "is element", "insertion sequence")

raw = json.load(open(f"{ROOT}/data2/features/features2.json"))
feats = {k.replace("ref|", "").strip("|"): v for k, v in raw.items()}
mob_len, hou_len = [], []
bnds = {}
for acc, fl in feats.items():
    cd = [(s, e, p) for s, e, k, p in fl if k == "CDS" and 300 < e - s < 20000]
    m = [(s, e) for s, e, p in cd if any(x in (p or "").lower() for x in MOB_KW)]
    h = [(s, e) for s, e, p in cd if not any(x in (p or "").lower() for x in ARG_KW + MOB_KW)]
    mob_len += [e - s for s, e in m]; hou_len += [e - s for s, e in h]
    bnds[acc] = (set([x for s, e in m for x in (s, e)]), set([x for s, e in h for x in (s, e)]))

q = lambda a: dict(median=int(np.median(a)), p25=int(np.percentile(a, 25)), p75=int(np.percentile(a, 75)),
                   le2000=round(float(np.mean(np.array(a) <= 2000)), 3), n=len(a))
print("MGE CDS len:", q(mob_len))
print("Housekeeping CDS len:", q(hou_len))

df = pd.read_csv(f"{ROOT}/data2/t1w.tsv", sep="\t")
def in_win(s, e, p):  # boundary point inside [p-1000, p+1000]
    return s >= p - 1000 and s <= p + 1000
same, other = [], []
for acc, p, lab in zip(df.acc, df.pos, df.label):
    if acc not in bnds: continue
    mb, hb = bnds[acc]
    tgt = mb if lab == 1 else hb
    # 窗口内其他边界（排除中心点本身 ±5bp）
    cnt_same = sum(1 for x in tgt if abs(x - p) > 5 and abs(x - p) <= 1000)
    cnt_oth = sum(1 for x in (hb if lab == 1 else mb) if abs(x - p) <= 1000)
    same.append(cnt_same >= 1); other.append(cnt_oth >= 1)
df["same_other_bnd"] = same; df["other_type_bnd"] = other
print("\n窗口内出现 ≥2 条同类边界的比例 (label=1 后 / label=0 前):")
print(df.groupby("label")[["same_other_bnd", "other_type_bnd"]].mean().round(3).to_string())
# 正样本中，完整 MGE 元件（两侧边界都在窗口内）的比例
full = []
for acc, p, lab in zip(df.acc, df.pos, df.label):
    if lab != 1 or acc not in bnds: full.append(False); continue
    mb = bnds[acc][0]
    full.append(any(abs(x - p) > 5 and abs(x - p) < 1500 for x in mb))
df["complete_element"] = full
print("complete element (paired boundary within 1.5kb):", round(float(df.complete_element.mean()), 3))
print(df.groupby("label")["complete_element"].mean().round(3).to_string())
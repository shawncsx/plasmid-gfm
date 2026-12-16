# -*- coding: utf-8 -*-
"""Bootstrap CI over genera + paired sign-flip tests for the key comparisons.

Reads local results/*.json (copied from server) and writes paper/stats_ci.md.
"""
import json
import os
import random
from pathlib import Path

import numpy as np

ROOT = Path(os.environ.get("PLASMID_GFM_ROOT", Path(__file__).resolve().parents[1]))
RES = str(ROOT / "results")
OUT = str(ROOT / "paper" / "stats_ci.md")
HOLD = ["Klebsiella", "Staphylococcus", "Enterococcus", "Levilactobacillus",
        "Acinetobacter", "Escherichia", "Borreliella"]
RNG = np.random.default_rng(20261216)
B = 20000


def load_hold7(task, tag):
    fn = {
        "frozen": {"T1": "t1w_base_L12.json", "T2": "t2w_base_L12.json", "T3": "t3w_L12.json"},
        "v4": {"T1": "t1w_v4_L12.json", "T2": "t2w_v4_L12.json", "T3": "t3w_v4_L12.json"},
        "v4s1": {"T1": "t1w_v4s1_L12.json", "T2": "t2w_v4s1_L12.json", "T3": "t3w_v4s1_L12.json"},
        "v4filt": {"T1": "t1w_v4filt_L12.json", "T2": "t2w_v4filt_L12.json", "T3": "t3w_v4filt_L12.json"},
        "v4filt_s1": {"T1": "t1w_v4filt_s1_L12.json", "T2": "t2w_v4filt_s1_L12.json", "T3": "t3w_v4filt_s1_L12.json"},
        "v4ctrl": {"T1": "t1w_v4ctrl_L12.json", "T2": "t2w_v4ctrl_L12.json", "T3": "t3w_v4ctrl_L12.json"},
        "v4ctrl_s1": {"T1": "t1w_v4ctrl_s1_L12.json", "T2": "t2w_v4ctrl_s1_L12.json", "T3": "t3w_v4ctrl_s1_L12.json"},
    }[tag][task]
    d = json.load(open(os.path.join(RES, fn)))
    return np.array([d[g] for g in HOLD], dtype=float)


def load_wide2k(task, tag):
    fn = f"lgout_{task.lower()}w_{tag}.json"
    d = json.load(open(os.path.join(RES, fn)))
    return {g: float(v["auc"]) for g, v in d["per_genus"].items()}


def load_wide500(task, tag):
    if tag == "frozen":
        d = json.load(open(os.path.join(RES, "lgout.json")))[task]
    elif tag == "v3":
        d = json.load(open(os.path.join(RES, f"lgout500_v3_{task}.json")))
    elif tag == "v3s1":
        d = json.load(open(os.path.join(RES, f"lgout500_v3s1_{task}.json")))
    else:
        raise ValueError(tag)
    return {g: float(v["L12"][0]) for g, v in d["per_genus"].items()}


def boot_mean(x, rng=None, B=B):
    rng = rng or RNG
    x = np.asarray(x, float)
    idx = rng.integers(0, len(x), size=(B, len(x)))
    bs = x[idx].mean(1)
    return float(x.mean()), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))


def paired(a, b, rng=None, exact_max=14, M=40000):
    """paired difference a-b: mean, 95% CI, two-sided sign-flip p, improved count."""
    rng = rng or RNG
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    d = a - b
    n = len(d)
    m, lo, hi = boot_mean(d, rng)
    if n <= exact_max:
        # exact sign-flip over all assignments
        signs = ((np.arange(1 << n)[:, None] >> np.arange(n)) & 1) * 2 - 1
        perm = (signs * d).mean(1)
    else:
        s = rng.choice([-1.0, 1.0], size=(M, n))
        perm = (s * d[None, :]).mean(1)
    p = float((np.abs(perm) >= abs(d.mean()) - 1e-12).mean())
    return m, lo, hi, p, int((d > 0).sum()), n


def fmt_ci(m, lo, hi):
    return f"{m:.3f} [{lo:.3f}, {hi:.3f}]"


def main():
    out = []
    out.append("# Statistical checks (bootstrap over genera, paired sign-flip tests)\n")
    out.append(f"Bootstrap resamples = {B}, percentile 95% CI; paired test = two-sided sign-flip "
               "permutation test of the per-genus mean difference (exact for n<=14, 40k random for larger n). "
               "All numbers computed from `results/*.json`.\n")

    out.append("\n## A. 27/7 split (2 kb), 7 holdout genera\n")
    out.append("| Task | Method | mean | 95% CI | worst genus |")
    out.append("|---|---|---|---|---|")
    store = {}
    for task in ["T1", "T2", "T3"]:
        base = load_hold7(task, "frozen")
        v4 = 0.5 * (load_hold7(task, "v4") + load_hold7(task, "v4s1"))
        filt = 0.5 * (load_hold7(task, "v4filt") + load_hold7(task, "v4filt_s1"))
        store[(task, "frozen")] = base
        store[(task, "v4")] = v4
        store[(task, "v4filt")] = filt
        for name, arr in [("frozen", base), ("v4 (2 seeds avg)", v4), ("v4 genus-filtered (2 seeds avg)", filt)]:
            m, lo, hi = boot_mean(arr)
            out.append(f"| {task} | {name} | {m:.3f} | [{lo:.3f}, {hi:.3f}] | {arr.min():.3f} ({HOLD[int(arr.argmin())]}) |")

    out.append("\n### Paired contrasts, 27/7 split (2 kb)\n")
    out.append("| Task | Contrast | Δmean | 95% CI | p (sign-flip) | genera improved |")
    out.append("|---|---|---|---|---|---|")
    for task in ["T1", "T2", "T3"]:
        b, v4, filt = store[(task, "frozen")], store[(task, "v4")], store[(task, "v4filt")]
        for name, a in [("v4 unfiltered − frozen", v4), ("v4 filtered − frozen", filt),
                        ("v4 filtered − v4 unfiltered", filt)]:
            ref = v4 if name.endswith("unfiltered") and "−" in name and name.startswith("v4 filtered") else b
            m, lo, hi, p, k, n = paired(a, ref)
            out.append(f"| {task} | {name} | {m:+.3f} | [{lo:+.3f}, {hi:+.3f}] | {p:.3f} | {k}/{n} |")

    out.append("\n## B. Wide leave-one-genus-out (2 kb)\n")
    out.append("| Task | Method | n genera | mean | 95% CI | worst |")
    out.append("|---|---|---|---|---|---|")
    wstore = {}
    for task in ["T1", "T2", "T3"]:
        for tag, label in [("2k", "frozen"), ("v3", "v3 (512)"), ("v4", "v4 seed0"),
                           ("v4s1", "v4 seed1"), ("v4filt", "v4 filtered seed0"), ("v4filt_s1", "v4 filtered seed1"),
                           ("v4ctrl", "v4 random-subset seed0"), ("v4ctrl_s1", "v4 random-subset seed1")]:
            d = load_wide2k(task, tag)
            gens = list(d)
            arr = np.array([d[g] for g in gens])
            m, lo, hi = boot_mean(arr)
            out.append(f"| {task} | {label} | {len(gens)} | {m:.3f} | [{lo:.3f}, {hi:.3f}] | {arr.min():.3f} ({gens[int(arr.argmin())]}) |")
        # paired contrasts on common genera
        base = load_wide2k(task, "2k")
        v3 = load_wide2k(task, "v3")
        v4 = load_wide2k(task, "v4")
        v4s1 = load_wide2k(task, "v4s1")
        filt = load_wide2k(task, "v4filt")
        filt_s1 = load_wide2k(task, "v4filt_s1")
        gens = sorted(set(base) & set(v4) & set(v4s1) & set(filt) & set(filt_s1) & set(v3))
        wstore[task] = (base, v4, v4s1, filt, filt_s1, gens)

    out.append("\n### Paired contrasts, wide 2 kb (common genera)\n")
    out.append("| Task | Contrast | Δmean | 95% CI | p (sign-flip) | genera improved |")
    out.append("|---|---|---|---|---|---|")
    for task in ["T1", "T2", "T3"]:
        base, v4, v4s1, filt, filt_s1, gens = wstore[task]
        def arr(d):
            return np.array([d[g] for g in gens])
        v4m = 0.5 * (arr(v4) + arr(v4s1))
        fm = 0.5 * (arr(filt) + arr(filt_s1))
        b = arr(base)
        for name, a, ref in [
            ("v3 − frozen", arr(load_wide2k(task, "v3")), b),
            ("v4 (2 seeds avg) − frozen", v4m, b),
            ("v4 filtered (2 seeds avg) − frozen", fm, b),
            ("v4 unfiltered − v4 filtered", v4m, fm),
        ]:
            m, lo, hi, p, k, n = paired(a, ref)
            out.append(f"| {task} | {name} | {m:+.3f} | [{lo:+.3f}, {hi:+.3f}] | {p:.3f} | {k}/{n} |")

    out.append("\n### Wide 2 kb, filtered adapter split: zero-shot genera vs in-corpus genera\n")
    out.append("| Task | Subset | n | frozen mean | filtered mean | Δ | 95% CI | p |")
    out.append("|---|---|---|---|---|---|---|---|")
    for task in ["T1", "T2", "T3"]:
        base, v4, v4s1, filt, filt_s1, gens = wstore[task]
        zs = [g for g in gens if g in HOLD]
        inc = [g for g in gens if g not in HOLD]
        for name, sub in [("zero-shot (holdout)", zs), ("in-corpus", inc)]:
            b = np.array([base[g] for g in sub])
            f = np.array([0.5 * (filt[g] + filt_s1[g]) for g in sub])
            m, lo, hi, p, k, n = paired(f, b)
            out.append(f"| {task} | {name} | {len(sub)} | {b.mean():.3f} | {f.mean():.3f} | {m:+.3f} | [{lo:+.3f}, {hi:+.3f}] | {p:.3f} |")

    out.append("\n## C. Wide leave-one-genus-out at 500 bp (v3 vs frozen)\n")
    out.append("| Task | Method | n genera | mean | 95% CI | worst |")
    out.append("|---|---|---|---|---|---|")
    for task in ["T1", "T2", "T3"]:
        for tag, label in [("frozen", "frozen"), ("v3", "v3 seed0"), ("v3s1", "v3 seed1")]:
            d = load_wide500(task, tag)
            gens = list(d)
            arr = np.array([d[g] for g in gens])
            m, lo, hi = boot_mean(arr)
            out.append(f"| {task} | {label} | {len(gens)} | {m:.3f} | [{lo:.3f}, {hi:.3f}] | {arr.min():.3f} ({gens[int(arr.argmin())]}) |")
    out.append("\n| Task | Contrast | Δmean | 95% CI | p (sign-flip) | genera improved |")
    out.append("|---|---|---|---|---|---|")
    for task in ["T1", "T2", "T3"]:
        b = load_wide500(task, "frozen")
        for tag, label in [("v3", "v3 seed0 − frozen"), ("v3s1", "v3 seed1 − frozen")]:
            a = load_wide500(task, tag)
            gens = sorted(set(a) & set(b))
            m, lo, hi, p, k, n = paired(np.array([a[g] for g in gens]), np.array([b[g] for g in gens]))
            out.append(f"| {task} | {label} | {m:+.3f} | [{lo:+.3f}, {hi:+.3f}] | {p:.3f} | {k}/{n} |")

    out.append("\n## D. Corpus-size control: random 701-plasmid subset (2 kb, holdout genera kept)\n")
    out.append("| Task | Method | mean | 95% CI | worst genus |")
    out.append("|---|---|---|---|---|")
    for task in ["T1", "T2", "T3"]:
        base = load_hold7(task, "frozen")
        ctrl = 0.5 * (load_hold7(task, "v4ctrl") + load_hold7(task, "v4ctrl_s1"))
        for name, arr in [("frozen", base), ("v4 random-subset (2 seeds avg)", ctrl)]:
            m, lo, hi = boot_mean(arr)
            out.append(f"| {task} | {name} | {m:.3f} | [{lo:.3f}, {hi:.3f}] | {arr.min():.3f} ({HOLD[int(arr.argmin())]}) |")
    out.append("\n### Paired contrasts, 27/7 split (2 kb): random-subset control\n")
    out.append("| Task | Contrast | Δmean | 95% CI | p (sign-flip) | genera improved |")
    out.append("|---|---|---|---|---|---|")
    for task in ["T1", "T2", "T3"]:
        b = load_hold7(task, "frozen")
        v4 = 0.5 * (load_hold7(task, "v4") + load_hold7(task, "v4s1"))
        filt = 0.5 * (load_hold7(task, "v4filt") + load_hold7(task, "v4filt_s1"))
        ctrl = 0.5 * (load_hold7(task, "v4ctrl") + load_hold7(task, "v4ctrl_s1"))
        for name, a, ref in [("random-subset − frozen", ctrl, b), ("random-subset − v4 unfiltered", ctrl, v4),
                             ("random-subset − v4 filtered", ctrl, filt)]:
            m, lo, hi, p, k, n = paired(a, ref)
            out.append(f"| {task} | {name} | {m:+.3f} | [{lo:+.3f}, {hi:+.3f}] | {p:.3f} | {k}/{n} |")

    out.append("\n### Wide 2 kb: random-subset control\n")
    out.append("| Task | Contrast | Δmean | 95% CI | p (sign-flip) | genera improved |")
    out.append("|---|---|---|---|---|---|")
    for task in ["T1", "T2", "T3"]:
        base = load_wide2k(task, "2k")
        v4 = load_wide2k(task, "v4"); v4s1 = load_wide2k(task, "v4s1")
        filt = load_wide2k(task, "v4filt"); filt_s1 = load_wide2k(task, "v4filt_s1")
        ctrl = load_wide2k(task, "v4ctrl"); ctrl_s1 = load_wide2k(task, "v4ctrl_s1")
        gens = sorted(set(base) & set(v4) & set(v4s1) & set(filt) & set(filt_s1) & set(ctrl) & set(ctrl_s1))
        def arr(d):
            return np.array([d[g] for g in gens])
        b = arr(base); v4m = 0.5 * (arr(v4) + arr(v4s1)); fm = 0.5 * (arr(filt) + arr(filt_s1)); cm = 0.5 * (arr(ctrl) + arr(ctrl_s1))
        for name, a, ref in [("random-subset − frozen", cm, b), ("random-subset − v4 unfiltered", cm, v4m),
                             ("random-subset − v4 filtered", cm, fm), ("v4 unfiltered − v4 filtered", v4m, fm)]:
            m, lo, hi, p, k, n = paired(a, ref)
            out.append(f"| {task} | {name} | {m:+.3f} | [{lo:+.3f}, {hi:+.3f}] | {p:.3f} | {k}/{n} |")

    text = "\n".join(out) + "\n"
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as f:
        f.write(text)
    print(text)
    print("wrote", OUT)


if __name__ == "__main__":
    main()
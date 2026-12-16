#!/usr/bin/env python
"""P0-1 sensitivity: re-run headline 27/7 comparisons after excluding windows
from plasmids with detectable GTDB overlap.

Two exclusion sets:
  clean_rep: plasmids whose source assembly accession matched a GTDB R220
             species representative (77/1500; sequence containment >=0.9 confirmed by Mash).
  clean_all: plasmids matching any GTDB R220 genome row (534/1500; metadata only).
NOTE: "clean" = no detectable overlap in the audited GTDB component, NOT
provably unseen (other corpora, phages and internal MAGs are unaudited).
"""
import json, os, sys
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score

ROOT = "/path/to/plasmid_gfm_pilot"
HOLD = ["Klebsiella", "Staphylococcus", "Enterococcus", "Levilactobacillus",
        "Acinetobacter", "Escherichia", "Borreliella"]


def load_flag_set(path):
    s = set()
    with open(path) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix = {k: i for i, k in enumerate(hdr)}
        for line in f:
            c = line.rstrip("\n").split("\t")
            if c[ix["gtdb_match"]] != "none":
                s.add(c[ix["plasmid_acc"]])
    return s


def main():
    acc2g = {}
    for line in open(f"{ROOT}/data2/meta_plasmids.jsonl"):
        d = json.loads(line)
        hd = d.get("header", "").split()
        acc2g[d["accession"]] = hd[1] if len(hd) > 1 else "NA"
    f_rep = load_flag_set(f"{ROOT}/results/p0_1_gtdb_join.tsv")
    f_all = load_flag_set(f"{ROOT}/results/p0_1_gtdb_join_all.tsv") if os.path.exists(f"{ROOT}/results/p0_1_gtdb_join_all.tsv") else set(f_rep)
    filters = {"unfiltered": set(), "clean_rep": f_rep, "clean_all": f_all}
    methods = {
        "frozen": {"npz": "{}_emb.npz"},
        "v4_s0": {"npz": "{}_emb_lora4.npz"},
        "v4_s1": {"npz": "{}_emb_lora4s1.npz"},
        "v4filt_s0": {"npz": "{}_emb_lora4filt.npz"},
        "v4filt_s1": {"npz": "{}_emb_lora4filt_s1.npz"},
    }
    out = {"holdout_genera": HOLD, "n_flag_rep": len(f_rep), "n_flag_all": len(f_all),
           "note": "clean = no detectable overlap in audited GTDB R220 component; not provably unseen",
           "results": {}}
    for fname, flag in filters.items():
        out["results"][fname] = {}
        for T in ["t1w", "t2w", "t3w"]:
            tsv = f"{ROOT}/data2/{T}.tsv"
            df0 = pd.read_csv(tsv, sep="\t")
            df0["genus"] = df0.acc.map(acc2g)
            keep = ~df0.acc.isin(flag).values
            df = df0[keep].reset_index(drop=True)
            y = df.label.values; g = df.genus.values
            tr = ~np.isin(g, HOLD); te = ~tr
            task_res = {"n_total": int(len(df0)), "n_kept": int(len(df)),
                        "n_removed": int((~keep).sum()), "methods": {}}
            for mname, spec in methods.items():
                npz = f"{ROOT}/results/" + spec["npz"].format(T)
                if not os.path.exists(npz):
                    continue
                z = np.load(npz)
                if "L12" not in z.files:
                    continue
                X = z["L12"][keep]
                if tr.sum() < 10 or len(np.unique(y[tr])) < 2:
                    continue
                clf = make_pipeline(StandardScaler(), LogisticRegression(max_iter=800, solver="lbfgs"))
                clf.fit(X[tr], y[tr])
                per = {}
                for gname in HOLD:
                    mm = g == gname
                    if mm.sum() > 20 and len(np.unique(y[mm])) == 2:
                        per[gname] = float(roc_auc_score(y[mm], clf.predict_proba(X[mm])[:, 1]))
                vals = list(per.values())
                task_res["methods"][mname] = {
                    "mean": float(np.mean(vals)) if vals else None,
                    "min": float(np.min(vals)) if vals else None,
                    "worst": min(per, key=per.get) if per else None,
                    "n_holdout_with_windows": len(per), "per_genus": per}
                print(fname, T, mname, "mean %.4f min %.4f n=%d" %
                      (np.mean(vals), np.min(vals), len(per)), flush=True)
            out["results"][fname][T] = task_res
    json.dump(out, open(f"{ROOT}/results/p0_1_clean_hold7.json", "w"), indent=1)
    print("saved results/p0_1_clean_hold7.json", flush=True)


if __name__ == "__main__":
    main()
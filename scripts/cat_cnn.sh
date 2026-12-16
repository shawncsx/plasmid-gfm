#!/bin/bash
cd /path/to/plasmid_gfm_pilot/results
for f in cnn_T1.json cnn_T2.json cnn_T3.json; do echo "== $f"; cat $f; echo; done
echo "== v4 two seeds =="
python3 - <<'EOF'
import json, glob
def g(p):
    return json.load(open(p))
for t, a, b in [("T1","t1w_v4_L12.json","t1w_v4s1_L12.json"),
                ("T2","t2w_v4_L12.json","t2w_v4s1_L12.json"),
                ("T3","t3w_v4_L12.json","t3w_v4s1_L12.json")]:
    x, y = g(a), g(b)
    print(t, "seed0", x["mean"], x["min"], "seed1", y["mean"], y["min"])
EOF
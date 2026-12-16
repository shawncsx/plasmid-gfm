#!/bin/bash
python3 - <<'EOF'
import json
p = "/path/to/plasmid_gfm_pilot/results/bench_dnabert2_500.json"
d = json.load(open(p))
for t in ["T1", "T2", "T3"]:
    h = d["hold7"][t]
    best = max(h, key=lambda l: h[l]["mean"])
    print(t, "L12", round(h["L12"]["mean"], 3), round(h["L12"]["min"], 3),
          "| best", best, round(h[best]["mean"], 3), round(h[best]["min"], 3))
EOF
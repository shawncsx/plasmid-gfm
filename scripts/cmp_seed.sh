#!/bin/bash
cd /path/to/plasmid_gfm_pilot/results
for f in lora3_hold7.json lora3s1_hold7.json frozen_hold7.json; do
  echo "== $f"
  python3 -c "
import json
d=json.load(open('$f'))
for t in ['T1','T2','T3']:
    r=d[t]
    print(t, round(r['_mean'],3), round(r['_min'],3), {k:round(v,3) for k,v in r.items() if k not in ('_mean','_min','train_auc')})
"
done
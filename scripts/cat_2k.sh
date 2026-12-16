#!/bin/bash
cd /path/to/plasmid_gfm_pilot/results
for f in t1w_base_L6.json t1w_base_L12.json t1w_v3_L6.json t1w_v3_L12.json t2w_base_L6.json t2w_base_L12.json t2w_v3_L6.json t2w_v3_L12.json t3w_L12.json t3w_L12_v3.json; do
  echo "== $f"
  cat $f 2>/dev/null || echo missing
done
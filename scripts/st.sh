#!/bin/bash
cd /path/to/plasmid_gfm_pilot/logs/lg500
for f in *.log; do
  n=$(grep -ac '^T' "$f")
  echo "$f lines=$n  $(tail -1 "$f" | cut -c1-90)"
done
echo "--- nt50"
ls -la /Date/user/models/nt50/pytorch_model.bin 2>/dev/null
tail -2 /path/to/plasmid_gfm_pilot/logs/nt50.log
ls /path/to/plasmid_gfm_pilot/results/lgout500_*.json 2>/dev/null | wc -l
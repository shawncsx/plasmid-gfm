#!/bin/bash
cd /path/to/plasmid_gfm_pilot
for i in $(seq 1 480); do
  if grep -aq "ALL DONE" logs/dl_dna.log 2>/dev/null; then break; fi
  sleep 30
done
if grep -aq "ALL DONE" logs/dl_dna.log 2>/dev/null; then
  bash run_bench.sh
else
  echo "download not finished"
fi
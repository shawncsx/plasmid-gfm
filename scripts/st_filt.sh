#!/bin/bash
cd /path/to/plasmid_gfm_pilot
date +%H:%M:%S
for f in logs/filt_emb_*.log; do echo -n "$f: "; tail -c 100 "$f" | tr '\n' ' '; echo; done
echo "--- eval"
tail -n 4 logs/filt_eval.log 2>/dev/null
echo "--- lgout"
tail -n 4 logs/filt_lgout.log 2>/dev/null
echo "--- results"
ls results | grep v4filt | tr '\n' ' '
echo
ps -eo pid,etime,cmd | grep -E 'embed_tasks_lora|eval_win|eval_lgout' | grep -v grep | head -3
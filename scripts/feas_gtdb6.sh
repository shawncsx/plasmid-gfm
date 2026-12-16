#!/bin/bash
cd /path/to/plasmid_gfm_pilot/audit
ls -lh
curl -sL --max-time 60 -r 0-3000000 https://data.gtdb.ecogenomic.org/releases/release220/220.0/bac120_metadata_r220.tsv.gz -o partial.gz
ls -lh partial.gz
gzip -dc partial.gz 2>/dev/null | head -n 1 | tr '\t' '\n' | nl | head -n 80
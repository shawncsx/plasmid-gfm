#!/bin/bash
mkdir -p /path/to/plasmid_gfm_pilot/audit
cd /path/to/plasmid_gfm_pilot/audit
curl -sIL --max-time 30 https://data.gtdb.ecogenomic.org/releases/release220/220.0/bac120_metadata_r220.tsv.gz | grep -Ei 'HTTP/|content-length'
curl -sL --max-time 300 -o bac120_metadata_r220.tsv.gz https://data.gtdb.ecogenomic.org/releases/release220/220.0/bac120_metadata_r220.tsv.gz
ls -lh bac120_metadata_r220.tsv.gz
gzip -dc bac120_metadata_r220.tsv.gz | head -n 1 | tr '\t' '\n' | nl | head -n 60
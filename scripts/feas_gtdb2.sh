#!/bin/bash
for u in https://data.gtdb.ecogenomic.org/releases/release220/ https://data.gtdb.ecogenomic.org/releases/release220/220.0/ https://data.gtdb.ecogenomic.org/releases/latest/; do
  echo "=== $u"
  curl -sL --max-time 30 "$u" | head -n 80
done
echo "=== latest metadata head"
curl -sL --max-time 120 https://data.gtdb.ecogenomic.org/releases/latest/bac120_metadata.tsv.gz | gzip -dc | head -n 1 | tr '\t' '\n' | head -n 50
#!/bin/bash
for f in bac120_metadata_r220.tsv.gz bac120_metadata.tsv.gz bac120_taxonomy_r220.tsv.gz bac120_taxonomy.tsv.gz; do
  code=$(curl -sI --max-time 20 "https://data.gtdb.ecogenomic.org/releases/release220/220.0/$f" | head -n 1 | tr -d '\r')
  echo "$f -> $code"
done
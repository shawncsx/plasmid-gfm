#!/bin/bash
curl -sI --max-time 30 https://data.gtdb.ecogenomic.org/releases/release220/220.0/bac120_metadata_r220.tar.gz | head -n 5
echo ===
curl -sL --max-time 30 https://data.gtdb.ecogenomic.org/releases/release220/220.0/ | grep -oE 'href="[^"]*"' | head -n 40
echo ===
curl -sL --max-time 30 https://data.gtdb.ecogenomic.org/releases/latest/ | grep -oE 'href="[^"]*metadata[^"]*"' | head -n 10
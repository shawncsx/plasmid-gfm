#!/bin/bash
# P0-1 bounded pretraining-overlap audit (metadata join + Mash confirmation).
set -e
ROOT=/path/to/plasmid_gfm_pilot
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
cd "$ROOT"
mkdir -p audit results

# GTDB R220 metadata (~193 MB); skip if already downloaded.
if [ ! -s audit/bac120_metadata_r220.tsv.gz ]; then
  curl -L --retry 3 --max-time 1800 -o audit/bac120_metadata_r220.tsv.gz \
    https://data.gtdb.ecogenomic.org/releases/release220/220.0/bac120_metadata_r220.tsv.gz
fi

$PY scripts/p0_1_meta_map.py
$PY scripts/p0_1_gtdb_join.py
$PY scripts/p0_1_mash_audit.py
echo P01DONE
#!/bin/bash
# P1-5 step 1: DIAMOND blastx of the annotated plasmid corpus against
# mobileOG-db 2.0.1-90 (Brown 2025, Zenodo 10.5281/zenodo.15017925; 2.3 GB fasta).
# Same hit thresholds as the CARD audit: e<=1e-5, pident>=40, aln>=30 aa.
set -e
ROOT=/path/to/plasmid_gfm_pilot
D=/path/to/home/phylo_preanalysis/env/bin/diamond
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
M=$ROOT/mobileog
mkdir -p "$M"
cd "$ROOT"

FASTA=$M/mobileOGdb_90-2.0.fasta
if [ ! -s "$FASTA" ]; then
  echo "=== downloading mobileOG-db 2.0 fasta"
  curl -L --retry 3 --max-time 3600 -o "$FASTA.part" \
    "https://zenodo.org/records/15017925/files/mobileOGdb_90-2.0.fasta?download=1"
  mv "$FASTA.part" "$FASTA"
fi
grep -c '^>' "$FASTA" | head -1

if [ ! -s "$M/query_plasmids.fasta" ]; then
  $PY - <<'PYEOF'
import json
ROOT = "/path/to/plasmid_gfm_pilot"
raw = json.load(open(f"{ROOT}/data2/features/features2.json"))
keep = {k.replace("ref|", "").strip("|") for k in raw}
out = open(f"{ROOT}/mobileog/query_plasmids.fasta", "w")
n = 0
name, buf = None, []
def flush():
    global n
    if name is not None and name.split()[0] in keep:
        out.write(">" + name.split()[0] + "\n" + "".join(buf).upper() + "\n")
        n += 1
for line in open(f"{ROOT}/data2/plasmids.fasta"):
    if line.startswith(">"):
        flush(); name, buf = line[1:].strip(), []
    else:
        buf.append(line.strip())
flush(); out.close(); print("query plasmids", n)
PYEOF
fi

$D version
$D makedb --in "$FASTA" -d "$M/mobileog2" --threads 8 2>&1 | tail -3
$D blastx -q "$M/query_plasmids.fasta" -d "$M/mobileog2" -o "$M/mobileog_hits.tsv" \
  --outfmt 6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qframe stitle \
  --max-target-seqs 10 --evalue 1e-5 --threads 8 --sensitive 2>&1 | tail -5
wc -l "$M/mobileog_hits.tsv"
head -3 "$M/mobileog_hits.tsv" | cut -c1-200
echo MOBILEOGDONE

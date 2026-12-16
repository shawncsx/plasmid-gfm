#!/bin/bash
ROOT=/path/to/plasmid_gfm_pilot
cd $ROOT/card
rm -f card.tar.bz2
echo "== try diamond versions =="
cd $ROOT/tools
for v in 2.1.8 2.0.15; do
  curl -sL --max-time 100 -o d_$v.tar.gz "https://github.com/bbuchfink/diamond/releases/download/v${v}/diamond-linux64.tar.gz"
  ls -l d_$v.tar.gz
  mkdir -p d_$v && tar -xzf d_$v.tar.gz -C d_$v 2>/dev/null || true
  echo "-- $v --"; file d_$v/diamond 2>/dev/null; d_$v/diamond version 2>&1 | head -3; echo "rc=$?"
done
echo "== blast+ =="
if [ ! -x "$ROOT/tools/ncbi-blast/bin/blastx" ]; then
  cd $ROOT/tools
  curl -sL --max-time 240 -o blast.tar.gz "https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/ncbi-blast-2.16.0+-x64-linux.tar.gz"
  ls -lh blast.tar.gz
  tar -xzf blast.tar.gz || true
  ls -d ncbi-blast-* 2>/dev/null | head
fi
ls $ROOT/tools
echo "== card =="
cd $ROOT/card
curl -sL --max-time 600 -o card.tar.bz2 "https://card.mcmaster.ca/download/0/broadstreet-v3.2.9.tar.bz2"
ls -lh card.tar.bz2
tar -xjf card.tar.bz2 && ls -lh $ROOT/card | head -20
grep -c '^>' $ROOT/card/protein_fasta_protein_homolog_model.fasta 2>/dev/null
echo DIAG2DONE
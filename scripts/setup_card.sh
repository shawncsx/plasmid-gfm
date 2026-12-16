#!/bin/bash
set -e
ROOT=/path/to/plasmid_gfm_pilot
mkdir -p $ROOT/tools $ROOT/card
cd $ROOT/tools
echo "== diamond =="
if [ ! -x "$ROOT/tools/diamond" ]; then
  for v in 2.1.9 2.1.8 2.1.7; do
    curl -sL --max-time 120 -o diamond.tar.gz "https://github.com/bbuchfink/diamond/releases/download/v${v}/diamond-linux64.tar.gz" || true
    if tar -xzf diamond.tar.gz 2>/dev/null; then echo "diamond $v ok"; break; fi
  done
  chmod +x $ROOT/tools/diamond || true
fi
$ROOT/tools/diamond version || true
echo "== card =="
cd $ROOT/card
if [ ! -s card.json ]; then
  curl -sL --max-time 180 -o card.tar.bz2 "https://card.mcmaster.ca/download/0/broadstreet-v3.2.9.tar.bz2"
  ls -lh card.tar.bz2
  tar -xjf card.tar.bz2
fi
ls -lh $ROOT/card | head -20
head -2 $ROOT/card/protein_fasta_protein_homolog_model.fasta 2>/dev/null | cut -c1-120 || true
grep -c '^>' $ROOT/card/protein_fasta_protein_homolog_model.fasta 2>/dev/null || true
echo SETUPCARDDONE
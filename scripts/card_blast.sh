#!/bin/bash
set -e
ROOT=/path/to/plasmid_gfm_pilot
D=/path/to/home/phylo_preanalysis/env/bin/diamond
$D version
cd $ROOT/card
$D makedb --in protein_fasta_protein_homolog_model.fasta -d card_homolog --threads 16 2>&1 | tail -3
$D blastx -q query_plasmids.fasta -d card_homolog -o card_hits.tsv \
  --outfmt 6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qframe stitle \
  --max-target-seqs 10 --evalue 1e-5 --threads 24 --sensitive 2>&1 | tail -5
wc -l card_hits.tsv
head -3 card_hits.tsv | cut -c1-200
echo CARDBLASTDONE
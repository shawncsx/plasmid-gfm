#!/bin/bash
echo "== bins =="
ls /path/to/home/miniconda3/envs/transformer_env/bin | grep -iE 'diamond|blast|hmmer|seqkit|prodigal' || true
echo "== biopython =="
/path/to/home/miniconda3/envs/transformer_env/bin/python -c 'import Bio; print(Bio.__version__)' 2>&1 | tail -1
echo "== net github =="
curl -sI --max-time 15 https://raw.githubusercontent.com/bbuchfink/diamond/master/README.md | head -3
echo "== net card =="
curl -sI --max-time 15 https://card.mcmaster.ca/download/0/broadstreet-v3.2.9.tar.bz2 | head -5
echo "== net mobileog =="
curl -sI --max-time 15 https://mobileogdb.flsi.cloud.vt.edu/entries/download/1/Downloads_mobileOG-db-1-6-5-txt.tar.gz | head -5
echo "== df =="
df -h /Date | tail -1
echo "== mem/cpu =="
nproc; free -g | head -2
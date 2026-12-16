#!/bin/bash
ROOT=/path/to/plasmid_gfm_pilot
echo "== sizes =="
ls -l $ROOT/tools/diamond $ROOT/tools/d_2.0.15/diamond 2>/dev/null
file $ROOT/tools/d_2.0.15/diamond
echo "== run 2.0.15 =="
$ROOT/tools/d_2.0.15/diamond version 2>&1 | head -3; echo rc=$?
echo "== find diamond/blast =="
find /Date/user /path/to/home -maxdepth 6 \( -name diamond -o -name blastx -o -name blastp \) -type f 2>/dev/null | head
echo "== conda =="
ls /path/to/home/miniconda3/bin/conda /path/to/home/miniconda3/bin/mamba 2>/dev/null
/path/to/home/miniconda3/bin/conda --version 2>&1 | head -1
echo "== pip index check =="
curl -sI --max-time 10 https://files.pythonhosted.org/ | head -1
echo "== cpu =="
lscpu | grep -E 'Model name|Flags' | cut -c1-200
echo "== prep query =="
/path/to/home/miniconda3/envs/transformer_env/bin/python $ROOT/scripts/prep_card_query.py
ls -lh $ROOT/card/query_plasmids.fasta
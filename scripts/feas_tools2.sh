#!/bin/bash
which datasets || true
ls /path/to/home/phylo_preanalysis/env/bin/mash /path/to/home/phylo_preanalysis/env/bin/diamond
/path/to/home/phylo_preanalysis/env/bin/mash --version | head -n 2
which python3
python3 -c "import gzip,json; print('ok')"
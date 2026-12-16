#!/bin/bash
set -e
PY=/path/to/home/miniconda3/envs/transformer_env/bin/python
VENV=/Date/user/venv_tf4
if [ ! -d "$VENV" ]; then
  $PY -m venv --system-site-packages "$VENV"
fi
"$VENV/bin/python" -m pip install -q -i https://pypi.tuna.tsinghua.edu.cn/simple "transformers==4.46.3" "tokenizers<0.21" 2>&1 | tail -3
"$VENV/bin/python" -c "import transformers, torch; print('tf', transformers.__version__, 'torch', torch.__version__)"
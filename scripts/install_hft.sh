#!/bin/bash
/path/to/home/miniconda3/envs/transformer_env/bin/python -m pip install -q hf_transfer 2>&1 | tail -3
/path/to/home/miniconda3/envs/transformer_env/bin/python -c "import hf_transfer; print('hf_transfer', hf_transfer.__version__)"
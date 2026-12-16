#!/bin/bash
for u in https://huggingface.co https://hf-mirror.com https://www.modelscope.cn https://mirrors.tuna.tsinghua.edu.cn https://pypi.org; do
  code=$(timeout 15 curl -s -o /dev/null -w "%{http_code}" "$u")
  echo "$u -> $code"
done
echo "=== dns ==="
timeout 10 getent hosts huggingface.co
echo "=== proxy files ==="
cat ~/.bashrc 2>/dev/null | grep -a -i -E "proxy|HF_" 
cat ~/.pip/pip.conf 2>/dev/null
cat ~/.condarc 2>/dev/null
echo "=== history hint ==="
grep -a -i -E "hf-mirror|modelscope|snapshot_download" ~/.bash_history 2>/dev/null | tail -20
#!/bin/bash
echo "=== GPU ==="
nvidia-smi --query-gpu=index,name,memory.used,memory.total,utilization.gpu --format=csv
echo "=== DISK ==="
df -h /Date | tail -1
echo "=== NET ==="
timeout 20 curl -sI https://huggingface.co/api/models/zhihan1996/DNABERT-2-117M | head -3
echo "--- hf mirror ---"
timeout 20 curl -sI https://hf-mirror.com/api/models/zhihan1996/DNABERT-2-117M | head -3
echo "=== HF ENV ==="
env | grep -a -i -E "HF_|http_proxy|https_proxy"
echo "=== CACHE ==="
du -sh ~/.cache/huggingface 2>/dev/null
ls ~/.cache/huggingface/hub 2>/dev/null | head -20
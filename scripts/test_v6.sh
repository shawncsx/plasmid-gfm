#!/bin/bash
U="https://huggingface.co/zhihan1996/DNABERT-2-117M/resolve/main/pytorch_model.bin"
echo "--- ipv6 head ---"
timeout 20 curl -6 -sI "$U" | head -5
echo "--- ipv6 15s throughput ---"
timeout 20 curl -6 -sL -o /dev/null -w "%{size_download} bytes %{speed_download} B/s\n" --max-time 15 "$U"
echo "--- ipv4 head ---"
timeout 20 curl -4 -sI "$U" | head -5
echo "--- ipv4 15s throughput ---"
timeout 20 curl -4 -sL -o /dev/null -w "%{size_download} bytes %{speed_download} B/s\n" --max-time 15 "$U"
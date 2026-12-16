#!/bin/bash
U="https://hf-mirror.com/zhihan1996/DNABERT-2-117M/resolve/main/pytorch_model.bin"
timeout 20 curl -sIL "$U" | grep -a -i -E "accept-ranges|content-length|HTTP/"
echo "--- range test ---"
timeout 20 curl -sL -H "Range: bytes=1000000-1000999" -o /tmp/rt.bin -w "%{http_code} %{size_download}\n" "$U"
xxd /tmp/rt.bin | head -2
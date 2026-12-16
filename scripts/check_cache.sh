#!/bin/bash
D=/path/to/home/.cache/huggingface/hub/models--zhihan1996--DNABERT-2-117M
du -sh "$D"
find "$D" -type f -o -type l | head -30
echo "=== sizes ==="
ls -lL "$D"/blobs 2>/dev/null | head -20
ls -l "$D"/snapshots/* 2>/dev/null | head -20
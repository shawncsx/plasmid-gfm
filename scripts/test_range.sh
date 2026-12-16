#!/bin/bash
cd /tmp
rm -f p0.bin
timeout 30 curl -sL -r 0-5000000 -o p0.bin -w "%{http_code} %{size_download} %{speed_download}\n" https://hf-mirror.com/zhihan1996/DNABERT-2-117M/resolve/main/pytorch_model.bin
ls -l p0.bin
echo "=== 4 parallel 5MB ranges ==="
rm -f q*.bin
t0=$(date +%s)
for i in 0 1 2 3 4 5 6 7; do
  timeout 30 curl -sL -r $((i*5000000))-$(((i+1)*5000000-1)) -o q$i.bin https://hf-mirror.com/zhihan1996/DNABERT-2-117M/resolve/main/pytorch_model.bin &
done
wait
t1=$(date +%s)
du -cb q*.bin | tail -1
echo "elapsed $((t1-t0))s"
#!/bin/bash
echo "=== modelscope search ==="
timeout 25 curl -s "https://www.modelscope.cn/api/v1/dolphin/models?PageSize=8&PageNumber=1&Query=DNABERT" | head -c 1500
echo ""
timeout 25 curl -s "https://www.modelscope.cn/api/v1/dolphin/models?PageSize=8&PageNumber=1&Query=nucleotide+transformer" | head -c 1500
echo ""
echo "=== tools ==="
which aria2c hf_transfer 2>/dev/null
python -c "import hf_transfer; print('hf_transfer ok')" 2>/dev/null || echo "no hf_transfer"
echo "=== parallel speed test ==="
cd /tmp
for i in 0 1 2 3; do
  timeout 20 curl -s -r $((i*10000000))-$((i*10000000+9999999)) -o p$i.bin https://hf-mirror.com/zhihan1996/DNABERT-2-117M/resolve/main/pytorch_model.bin &
done
wait
ls -l p0.bin p1.bin p2.bin p3.bin
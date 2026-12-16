#!/bin/bash
timeout 25 curl -s -X POST "https://www.modelscope.cn/api/v1/dolphin/models" \
  -H "Content-Type: application/json" \
  -d '{"PageSize":5,"PageNumber":1,"Query":"dnabert","SortBy":"Default"}' | head -c 2000
echo ""
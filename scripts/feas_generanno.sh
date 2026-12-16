#!/bin/bash
echo "=== README"
curl -sL --max-time 30 https://hf-mirror.com/GenerTeam/GENERanno-prokaryote-0.5b-base/raw/main/README.md | head -n 120
echo "=== config"
curl -sL --max-time 30 https://hf-mirror.com/GenerTeam/GENERanno-prokaryote-0.5b-base/raw/main/config.json
echo
echo "=== class names"
curl -sL --max-time 30 https://hf-mirror.com/GenerTeam/GENERanno-prokaryote-0.5b-base/raw/main/modeling_generanno.py | grep -nE '^class |def forward' | head -n 30
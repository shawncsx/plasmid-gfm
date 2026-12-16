#!/bin/bash
curl -sI --max-time 20 https://huggingface.co | head -n 5
echo ===
env | grep -i proxy
echo ===
curl -sI --max-time 20 https://hf-mirror.com | head -n 5
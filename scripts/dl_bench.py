#!/usr/bin/env python
"""下载两个对照基座：DNABERT-2 (117M) 与 Nucleotide Transformer v2 500M。"""
import os
os.environ["HF_ENDPOINT"] = "https://hf-mirror.com"
os.environ["HF_HUB_ENABLE_HF_TRANSFER"] = "0"
from huggingface_hub import snapshot_download

DEST = "/Date/user/models"
os.makedirs(DEST, exist_ok=True)

for repo, name in [("zhihan1996/DNABERT-2-117M", "dnabert2"),
                   ("InstaDeepAI/nucleotide-transformer-v2-500m-multi-species", "nt500")]:
    p = snapshot_download(repo_id=repo, local_dir=f"{DEST}/{name}",
                          allow_patterns=["*.json", "*.bin", "*.safetensors", "*.txt", "*.py", "*.model"])
    print("OK", name, p, flush=True)
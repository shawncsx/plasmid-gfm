#!/usr/bin/env python
from transformers import AutoTokenizer
p = "/path/to/models/models/Genos-m"
tok = AutoTokenizer.from_pretrained(p, trust_remote_code=True)
print("len_tokenizer", len(tok), "vocab_size", tok.vocab_size)
s = "ACGTN"
print(tok(s)["input_ids"])
ids = tok(s)["input_ids"]
print([tok.convert_ids_to_tokens(int(i)) for i in ids])
print("init_kwargs", {k: getattr(tok, k, None) for k in ["model_max_length"]})
import torch, time
from transformers import AutoTokenizer, AutoModelForCausalLM
from peft import LoraConfig, get_peft_model
MODEL="/path/to/models/models/Genos-m"
tok=AutoTokenizer.from_pretrained(MODEL)
print("load", flush=True)
base=AutoModelForCausalLM.from_pretrained(MODEL, dtype=torch.bfloat16, device_map={"": "cuda:0"})
p=next(base.parameters())
print("param dtype", p.dtype, "allocated GB", torch.cuda.memory_allocated()/1e9, "reserved", torch.cuda.memory_reserved()/1e9, flush=True)
base.gradient_checkpointing_enable()
model=get_peft_model(base, LoraConfig(r=16, lora_alpha=32, lora_dropout=0.05, bias="none", target_modules=["q_proj","k_proj","v_proj","o_proj"], task_type="CAUSAL_LM"))
print("peft allocated GB", torch.cuda.memory_allocated()/1e9, flush=True)
seq="A"*2048
for bs in (1,2,4):
    torch.cuda.empty_cache(); torch.cuda.reset_peak_memory_stats()
    enc=tok([seq]*bs, return_tensors="pt", padding="max_length", truncation=True, max_length=2048)
    ids=enc["input_ids"].cuda(); mask=enc["attention_mask"].cuda()
    try:
        with torch.no_grad():
            t=time.time(); out=model(input_ids=ids, attention_mask=mask, output_hidden_states=True)
        print("fwd bs",bs,"sec %.2f"%(time.time()-t),"peak GB",torch.cuda.max_memory_allocated()/1e9, flush=True)
        del out
    except Exception as e:
        print("fwd bs",bs,"FAIL",repr(e), flush=True); break
    torch.cuda.empty_cache()
# one training step bs=1
torch.cuda.reset_peak_memory_stats(); model.train()
enc=tok([seq], return_tensors="pt", padding="max_length", truncation=True, max_length=2048)
ids=enc["input_ids"].cuda(); mask=enc["attention_mask"].cuda()
try:
    t=time.time(); out=model(input_ids=ids, attention_mask=mask, output_hidden_states=True)
    h=out.hidden_states[12].float(); loss=h.mean(); loss.backward()
    print("train bs1 sec %.2f"%(time.time()-t),"peak GB",torch.cuda.max_memory_allocated()/1e9, flush=True)
except Exception as e:
    print("train bs1 FAIL", repr(e), flush=True)
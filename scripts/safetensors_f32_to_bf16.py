"""Convert an F32 safetensors file to BF16 (round-to-nearest-even) to halve size.
usage: python safetensors_f32_to_bf16.py <in.safetensors> <out.safetensors>
The converted file is mathematically what torch loads when from_pretrained(..., dtype=torch.bfloat16)
is called on the original file.
"""
import json, struct, sys
import numpy as np

src, dst = sys.argv[1], sys.argv[2]
with open(src, "rb") as f:
    n = struct.unpack("<Q", f.read(8))[0]
    hdr = json.loads(f.read(n))
    data = f.read()
out_entries = {}
chunks = []
offset = 0
for k, v in hdr.items():
    if k == "__metadata__":
        continue
    assert v["dtype"] == "F32", (k, v["dtype"])
    s, e = v["data_offsets"]
    a = np.frombuffer(data, dtype="<f4", count=(e - s) // 4, offset=s)
    u = a.view("<u4").astype(np.uint32)
    rounded = u + np.uint32(0x7FFF) + ((u >> np.uint32(16)) & np.uint32(1))
    bf = (rounded >> np.uint32(16)).astype("<u2")
    b = bf.tobytes()
    out_entries[k] = {"dtype": "BF16", "shape": v["shape"], "data_offsets": [offset, offset + len(b)]}
    chunks.append(b)
    offset += len(b)
new_hdr = {}
if "__metadata__" in hdr:
    new_hdr["__metadata__"] = hdr["__metadata__"]
new_hdr.update(out_entries)
hb = json.dumps(new_hdr, separators=(",", ":")).encode("utf-8")
# pad to 8 bytes like safetensors
pad = (8 - len(hb) % 8) % 8
hb += b" " * pad
with open(dst, "wb") as f:
    f.write(struct.pack("<Q", len(hb)))
    f.write(hb)
    for c in chunks:
        f.write(c)
print("wrote", dst, "tensors", len(chunks), "bytes", 8 + len(hb) + offset)
print("orig", len(data), "new", offset)
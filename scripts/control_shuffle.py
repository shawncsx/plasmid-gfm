#!/usr/bin/env python
"""二核苷酸保真打乱：保留 GC 与相邻碱基频率，破坏高阶结构。用作组成基线控制。"""
import random, sys
import numpy as np

ROOT = "/path/to/plasmid_gfm_pilot"
rng = np.random.default_rng(7)


def dinuc_shuffle(seq, max_n=0.0):
    s = seq.replace("N", "")
    n = len(s)
    idx = {c: i for i, c in enumerate("ACGT")}
    arr = np.array([idx.get(c, -1) for c in s], dtype=np.int8)
    if (arr < 0).any():
        arr = arr[arr >= 0]
        n = len(arr)
    if n < 10:
        return s
    # 转移计数
    T = np.zeros((4, 4))
    np.add.at(T, (arr[:-1], arr[1:]), 1)
    P = T / T.sum(1, keepdims=True)
    cum = np.cumsum(P, axis=1)
    out = np.empty(n, dtype=np.int8)
    st = int(arr[0])
    out[0] = st
    u = rng.random(n - 1)
    for i in range(1, n):
        st = int(np.searchsorted(cum[st], u[i - 1]))
        if st > 3:
            st = 3
        out[i] = st
    return "".join("ACGT"[c] for c in out)


def main():
    src = f"{ROOT}/data/windows.fasta"
    dst = f"{ROOT}/data/windows_shuf.fasta"
    n = 0
    with open(src) as f, open(dst, "w") as g:
        head, buf = None, []
        for line in f:
            if line.startswith(">"):
                if head:
                    g.write(f">{head}\n{dinuc_shuffle(''.join(buf))}\n")
                    n += 1
                head, buf = line[1:].strip(), []
            else:
                buf.append(line.strip())
        if head:
            g.write(f">{head}\n{dinuc_shuffle(''.join(buf))}\n")
            n += 1
    print("shuffled", n)


if __name__ == "__main__":
    main()
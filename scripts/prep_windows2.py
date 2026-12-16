#!/usr/bin/env python
"""扩容版窗口切分：解析宿主物种，供"同宿主质粒 vs 宿主染色体"配对对照。"""
import collections, random, re

DATA = "/path/to/plasmid_gfm_pilot/data2"
WIN = 5000
rng = random.Random(13)
# 常见非物种前缀
SKIP = {"strain", "isolate", "plasmid", "unnamed", "complete", "chromosome", "contig", "scaffold"}


def read_fasta(path):
    name, buf = None, []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf).upper()
                name, buf = line[1:].strip(), []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf).upper()


def host_of(header):
    toks = header.split()
    if len(toks) < 3:
        return "unknown"
    body = toks[1:]
    words = []
    for t in body:
        if t.lower() in SKIP or t[0].isdigit():
            break
        words.append(t)
        if len(words) == 2:
            break
    return " ".join(words) if len(words) >= 2 else (words[0] if words else "unknown")


def gc(s):
    s2 = s.replace("N", "")
    return (s2.count("G") + s2.count("C")) / max(1, len(s2))


def picks(seq, k):
    if len(seq) < WIN:
        return []
    pos = list(range(0, len(seq) - WIN + 1, WIN))
    rng.shuffle(pos)
    return sorted(pos[:k])


def main():
    out = open(f"{DATA}/windows.tsv", "w")
    fa = open(f"{DATA}/windows.fasta", "w")
    out.write("idx\twindow_id\tgroup\tlabel\tstart\tgc\thost\n")
    idx = 0
    npl = nch = 0
    hosts = collections.Counter()
    for head, seq in read_fasta(f"{DATA}/plasmids.fasta"):
        acc = head.split()[0]
        host = host_of(head)
        for st in picks(seq, 3):
            w = seq[st:st + WIN]
            if w.count("N") / WIN > 0.05:
                continue
            fa.write(f">pl|{acc}|{st}\n{w}\n")
            out.write(f"{idx}\tpl|{acc}|{st}\t{acc}\tplasmid\t{st}\t{gc(w):.4f}\t{host}\n")
            idx += 1; npl += 1; hosts[host] += 1
    for head, seq in read_fasta(f"{DATA}/chromosomes.fasta"):
        acc = head.split()[0]
        host = host_of(head)
        for st in picks(seq, 60):
            w = seq[st:st + WIN]
            if w.count("N") / WIN > 0.05:
                continue
            fa.write(f">ch|{acc}|{st}\n{w}\n")
            out.write(f"{idx}\tch|{acc}|{st}\t{acc}\tchromosome\t{st}\t{gc(w):.4f}\t{host}\n")
            idx += 1; nch += 1; hosts[host] += 1
    out.close(); fa.close()
    print(f"pl_windows={npl} ch_windows={nch} total={idx}")
    print("top hosts:", hosts.most_common(12))


if __name__ == "__main__":
    main()
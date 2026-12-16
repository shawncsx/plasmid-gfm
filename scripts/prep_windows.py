#!/usr/bin/env python
"""把质粒与染色体切成 5kb 窗口，记录 GC 与分组，供嵌入与探针使用。

产物：
  data/windows.fasta
  data/windows.tsv   idx, window_id, group, label, start, gc, n_frac
"""
import os, random, json, collections

DATA = "/path/to/plasmid_gfm_pilot/data"
WIN = 5000
random.seed(13)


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


def gc(s):
    s = s.replace("N", "")
    return (s.count("G") + s.count("C")) / max(1, len(s))


def n_frac(s):
    return s.count("N") / max(1, len(s))


def sample_windows(seq, k, rng):
    if len(seq) < WIN:
        return []
    pos = list(range(0, len(seq) - WIN + 1, WIN))
    rng.shuffle(pos)
    return sorted(pos[:k])


def main():
    rng = random.Random(13)
    out_fa = open(f"{DATA}/windows.fasta", "w")
    out_tsv = open(f"{DATA}/windows.tsv", "w")
    out_tsv.write("idx\twindow_id\tgroup\tlabel\tstart\tgc\tn_frac\n")
    idx = 0
    stats = collections.Counter()

    # 质粒：每个质粒最多 3 个窗口
    n_pl = 0
    for head, seq in read_fasta(f"{DATA}/plasmids.fasta"):
        acc = head.split()[0]
        if len(seq) < WIN or len(seq) > 60000:
            continue
        n_pl += 1
        for start in sample_windows(seq, 3, rng):
            w = seq[start:start + WIN]
            if n_frac(w) > 0.05:
                continue
            out_fa.write(f">pl|{acc}|{start}\n{w}\n")
            out_tsv.write(f"{idx}\tpl|{acc}|{start}\t{acc}\tplasmid\t{start}\t{gc(w):.4f}\t{n_frac(w):.4f}\n")
            idx += 1
            stats["plasmid"] += 1

    # 染色体：每个基因组 60 个窗口
    n_ch = 0
    for head, seq in read_fasta(f"{DATA}/chromosomes.fasta"):
        acc = head.split()[0]
        n_ch += 1
        for start in sample_windows(seq, 60, rng):
            w = seq[start:start + WIN]
            if n_frac(w) > 0.05:
                continue
            out_fa.write(f">ch|{acc}|{start}\n{w}\n")
            out_tsv.write(f"{idx}\tch|{acc}|{start}\t{acc}\tchromosome\t{start}\t{gc(w):.4f}\t{n_frac(w):.4f}\n")
            idx += 1
            stats["chromosome"] += 1

    out_fa.close(); out_tsv.close()
    print(f"plasmids={n_pl} genomes={n_ch} windows={idx} {dict(stats)}")


if __name__ == "__main__":
    main()
#!/usr/bin/env python3
"""Prepare insert FASTA + dinucleotide-shuffled null FASTA for bowtie mapping.

Usage: prep_inserts.py INSERTS.tsv OUTDIR [--min-len 12] [--shuffles 10] [--seed 1]
       [--null shuffle|viral] [--viral-fasta VIRUS.fa] [--viral-strand plus|both]
--null viral replaces the dinucleotide shuffles with random windows of the same length cut from the
viral genome (plus strand by default), as a codon-structure-aware control for host-genome comparisons.
In that mode the virus-side tables of summarize_mapping.py are not meaningful (the nulls ARE viral).
INSERTS.tsv needs an 'insert_sequence' column. Identical sequences are collapsed;
n_reads in counts.tsv records how many reads carried each one.
"""
import argparse, csv, os, random
from collections import Counter, defaultdict


def dinuc_shuffle(seq, rng):
    """Altschul-Erickson shuffle: preserves dinucleotide counts and first/last base."""
    if len(seq) < 3:
        return seq
    last = seq[-1]
    nxt = defaultdict(list)
    for a, b in zip(seq, seq[1:]):
        nxt[a].append(b)
    while True:
        lastedge = {v: rng.choice(nxt[v]) for v in nxt if v != last}
        good = True
        for v in lastedge:
            seen, u = set(), v
            while u != last:
                if u in seen or u not in lastedge:
                    good = False
                    break
                seen.add(u)
                u = lastedge[u]
            if not good:
                break
        if good:
            break
    lists = {}
    for v, l in nxt.items():
        l = list(l)
        if v != last:
            l.remove(lastedge[v])
            rng.shuffle(l)
            l.append(lastedge[v])
        else:
            rng.shuffle(l)
        lists[v] = l
    out, v = [seq[0]], seq[0]
    pos = {k: 0 for k in lists}
    for _ in range(len(seq) - 1):
        u = lists[v][pos[v]]
        pos[v] += 1
        out.append(u)
        v = u
    return "".join(out)


def read_fasta(path):
    return "".join(l.strip().upper() for l in open(path) if not l.startswith(">"))


def revcomp(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def viral_window(genome, L, strand, rng):
    while True:
        i = rng.randrange(0, len(genome) - L + 1)
        w = genome[i:i + L]
        if set(w) <= set("ACGT"):
            return revcomp(w) if strand == "both" and rng.random() < 0.5 else w


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inserts")
    ap.add_argument("outdir")
    ap.add_argument("--min-len", type=int, default=12)
    ap.add_argument("--shuffles", type=int, default=10)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--null", choices=["shuffle", "viral"], default="shuffle")
    ap.add_argument("--viral-fasta")
    ap.add_argument("--viral-strand", choices=["plus", "both"], default="plus")
    a = ap.parse_args()
    if a.null == "viral" and not a.viral_fasta:
        ap.error("--null viral needs --viral-fasta")
    genome = read_fasta(a.viral_fasta) if a.null == "viral" else None
    os.makedirs(a.outdir, exist_ok=True)
    rng = random.Random(a.seed)

    counts, dropped = Counter(), Counter()
    with open(a.inserts) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            s = r["insert_sequence"].strip().upper()
            if len(s) < a.min_len:
                dropped["too_short"] += 1
            elif set(s) - set("ACGT"):
                dropped["non_ACGT"] += 1
            else:
                counts[s] += 1

    with open(os.path.join(a.outdir, "inserts.fa"), "w") as fa, \
         open(os.path.join(a.outdir, "null.fa"), "w") as nu, \
         open(os.path.join(a.outdir, "counts.tsv"), "w") as ct:
        ct.write("id\tsequence\tlength\tn_reads\n")
        for i, (s, n) in enumerate(sorted(counts.items())):
            sid = f"s{i}"
            fa.write(f">{sid}\n{s}\n")
            ct.write(f"{sid}\t{s}\t{len(s)}\t{n}\n")
            for j in range(a.shuffles):
                t = dinuc_shuffle(s, rng) if a.null == "shuffle" else viral_window(genome, len(s), a.viral_strand, rng)
                nu.write(f">{sid}_n{j}\n{t}\n")
    open(os.path.join(a.outdir, "null_mode.txt"), "w").write(a.null + "\n")
    print(f"unique inserts: {len(counts)}  reads: {sum(counts.values())}  dropped: {dict(dropped)}")


if __name__ == "__main__":
    main()

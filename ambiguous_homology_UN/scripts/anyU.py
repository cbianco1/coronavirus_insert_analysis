#!/usr/bin/env python3
"""Step 5. U at the cut: does any candidate placement of an insert have a U upstream of its origin (5') / as last insert base (3')?
Null: the whole candidate window moved to random genome-wide positions (200 repetitions).
Usage: anyU.py OC43|SC2   -> results/DS/anyU_summary.txt"""
import sys, random
from collections import defaultdict
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from common import *
ds = sys.argv[1]; I, R = paths(ds); g = genome(ds); gr = revcomp(g); N = len(g); comp = dict(zip("ACGT", "TGCA"))
def find(t):
    out = []; i, j = g.find(t), gr.find(t)
    if i >= 0: out.append(("+", i))
    if j >= 0: out.append(("-", N - j - len(t)))
    return out
def ends(st, p, L):
    if st == "+": return (g[p - 1] if p > 0 else "N"), g[p + L - 1]
    return (comp.get(g[p + L], "N") if p + L < N else "N"), comp[g[p]]
def load(fa):
    d = defaultdict(list); k = None
    for l in open(fa):
        if l[0] == ">": k = l[1:].strip().rsplit("|c", 1)[0]
        else: d[k].append(l.strip())
    return d
rng = random.Random(1); out = []
def run(fa, label):
    sets = []
    for k, seqs in load(fa).items():
        c = [(s,) + f[0] for s in seqs for f in [find(s)] if len(f) == 1]
        if c: sets.append(c)
    def stat(shift=0):
        a5 = a3 = m5 = m3 = 0
        for c in sets:
            u5 = u3 = 0
            for s, st, p in c:
                L = len(s); q = (p + shift - 1) % (N - L - 2) + 1 if shift else p
                x, y = ends(st, q, L); u5 += x == "T"; u3 += y == "T"
            a5 += u5 > 0; a3 += u3 > 0; m5 += u5 / len(c); m3 += u3 / len(c)
        n = len(sets); return a5 / n, a3 / n, m5 / n, m3 / n
    obs = stat(0); ng = [stat(rng.randrange(1, N)) for _ in range(200)]
    out.append(f"\n{label}: n inserts={len(sets)}  mean candidates={sum(len(c) for c in sets) / len(sets):.2f}")
    for i, nm in enumerate(("any cand. T upstream of origin (5')", "any cand. T last insert base (3')", "mean frac cands T upstream (5')", "mean frac cands T last base (3')")):
        for lab, nu in (("genome-wide", ng),):
            v = [x[i] for x in nu]; mu = sum(v) / len(v); sd = (sum((a - mu) ** 2 for a in v) / len(v)) ** .5
            out.append(f"  {nm:38s} obs {obs[i]:.3f}  null({lab}) {mu:.3f}+-{sd:.3f}  p<={(1 + sum(1 for a in v if a >= obs[i])) / (len(v) + 1):.3g}")
run(f"{I}/amb_cand.fasta", f"{ds} AMBIGUOUS inserts (all candidate placements)")
run(f"{I}/unambiguous.fasta", f"{ds} UNAMBIGUOUS inserts")
open(f"{R}/anyU_summary.txt", "w").write("\n".join(out) + "\n"); print("\n".join(out))

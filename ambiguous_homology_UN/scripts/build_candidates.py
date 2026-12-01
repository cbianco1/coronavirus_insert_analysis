#!/usr/bin/env python3
"""Step 2. For each ambiguous insert, write every equivalent boundary placement (rotation) that maps exactly once to the genome.
Usage: build_candidates.py OC43|SC2   -> intermediate/DS/amb_cand.fasta (ids read_id|c0, |c1 ...) and candidate_table.tsv"""
import sys
from collections import Counter
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from common import *
ds = sys.argv[1]; I, R = paths(ds); g = genome(ds); gr = revcomp(g)
h, rows = read_table(f"{I}/ambiguous.tsv"); nc = Counter(); none = 0
with open(f"{I}/amb_cand.fasta", "w") as f, open(f"{I}/candidate_table.tsv", "w") as t:
    t.write("read_id\tcandidate_id\tsequence\tstrand\tgenome_start_plus_coords\tinsert_sequence_as_called\tcalled_form\n")
    for r in rows:
        s = r["insert_sequence"]; c = int(r["ref_coord_before_insertion"]); k = 0
        for x in rotations(g, s, c):
            i, j = g.find(x), gr.find(x)
            if g.count(x) + gr.count(x) != 1: continue
            strand, start = ("+", i) if i >= 0 else ("-", len(g) - j - len(x))
            cid = f"{r['read_id']}|c{k}"; k += 1
            f.write(f">{cid}\n{x}\n"); t.write(f"{r['read_id']}\t{cid}\t{x}\t{strand}\t{start}\t{s}\t{'yes' if x == s else 'no'}\n")
        nc[k] += 1
print(ds, "ambiguous inserts:", len(rows), "| candidates per insert:", sorted(nc.items())[:7])

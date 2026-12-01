#!/usr/bin/env python3
"""Step 3. Microhomology (ambiguity) of the real inserts vs the same inserts at 20 random genome-wide sites.
Usage: microhomology.py OC43|SC2   -> results/DS/microhomology_summary.txt, intermediate/DS/insert_table.tsv"""
import sys, random
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from common import *
ds = sys.argv[1]; I, R = paths(ds); g = genome(ds); N = len(g)
h, rows = read_table(f"{I}/insert_set.tsv")
rng = random.Random({"OC43": 3, "SC2": 4}[ds])
real, far, tab = [], [], []
for r in rows:
    s = r["insert_sequence"]; c = int(r["ref_coord_before_insertion"])
    a = shift(g, s, c); real.append(a)
    f = [shift(g, s, rng.randrange(5, N - 5)) for _ in range(20)]
    far += f
    tab.append(r["read_id"] + "\t" + s + "\t" + r["ref_coord_before_insertion"] + "\t" + r["is_ambiguous"] + f"\t{a}\t{sum(1 for x in f if x) / 20:.3f}\t{sum(f) / 20:.3f}\n")
open(f"{I}/insert_table.tsv", "w").write("read_id\tinsert_sequence\tref_coord\tis_ambiguous\ttotal_shift\tnull_genome_ambiguous_frac\tnull_genome_mean_shift\n" + "".join(tab))
def pct(it, k): return 100 * sum(1 for x in it if x >= k) / len(it)
out = [f"{ds}: {len(rows)} inserts (>= {MIN_LEN} nt, distance >= {MIN_DIST}, length-scaled mismatch rule); ambiguous per file: {sum(1 for r in rows if r['is_ambiguous'] == 'yes')}",
       "microhomology = number of bases at the insert ends that match the genome flank (junction can slide)"]
for nm, it in (("real", real), ("genome-wide random null", far)):
    out.append(f"{nm:26s} n={len(it):7d}  any shift {pct(it, 1):.1f}%  >=2 {pct(it, 2):.1f}%  >=3 {pct(it, 3):.1f}%  >=5 {pct(it, 5):.1f}%")
open(f"{R}/microhomology_summary.txt", "w").write("\n".join(out) + "\n"); print("\n".join(out))

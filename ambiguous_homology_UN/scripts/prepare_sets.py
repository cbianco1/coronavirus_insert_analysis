#!/usr/bin/env python3
"""Step 1. Filter the *_amb.txt tables (ambiguous_sites.py output) and write the analysis sets.
Usage: prepare_sets.py OC43|SC2
Filters (same as the authors' unambiguous set): insert >=11 nt, origin position numeric/unique, distance >=1 bp from origin
(re-computed, see below), length-scaled mismatch rule. Shifts are re-computed from the genome as a check."""
import sys
import os as _os
_sys = sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from collections import Counter
from common import *
ds = sys.argv[1]; I, R = paths(ds); g = genome(ds)
h, rows = read_table(DATASETS[ds]["amb"])
log = [f"{ds}: input rows {len(rows)} ({dict(Counter(r['is_ambiguous'] for r in rows))})"]
# distance is re-computed the way ambiguous_sites.py defines it, |coord - (origin-1)|, so 0 = insert copied from the sequence right
# after the site (tandem duplication). Both *_amb.txt files carry |coord - origin| (offset by 1; adjacent = 1). The OC43 file already
# excludes those adjacent rows (minimum 4) but the SC2 file does not (2,227 rows at 1), so the file column is not used.
for r in rows:
    r["distance_in_file"] = r["distance"]
    r["distance"] = str(abs(int(r["ref_coord_before_insertion"]) - (int(r["position"]) - 1))) if r["position"].isdigit() else ""
h = h + ["distance_in_file"]
def step(name, keep):
    global rows
    n = len(rows); rows = [r for r in rows if keep(r)]; log.append(f"  {name}: {n} -> {len(rows)}")
step(f"insert_length >= {MIN_LEN}", lambda r: int(r["insert_length"]) >= MIN_LEN)
if "strand_mapping" in h:
    step("strand_mapping positive/negative (unique origin)", lambda r: r["strand_mapping"] in ("positive_strand", "negative_strand"))
else:
    step("origin position numeric (no strand_mapping column in this file)", lambda r: r["position"].isdigit())
step(f"distance (re-computed) >= {MIN_DIST}: not a tandem copy of the adjacent sequence", lambda r: r["distance"].isdigit() and int(r["distance"]) >= MIN_DIST)
step("length-scaled mismatch rule", lambda r: int(r["mismatches"]) <= allowed_mm(int(r["insert_length"])))
for r in rows: r["insert_sequence"] = r["insert_sequence"].upper().replace("U", "T")
bad = sum(1 for r in rows if shift(g, r["insert_sequence"], int(r["ref_coord_before_insertion"])) != int(r["right_shift"]) + int(r["left_shift"]))
log.append(f"  re-computed shifts disagree with file for {bad} of {len(rows)} rows")
log.append(f"  final: {len(rows)} inserts: {dict(Counter(r['is_ambiguous'] for r in rows))}; with N in sequence: {sum(1 for r in rows if set(r['insert_sequence']) - set('ACGT'))}")
cols = [c for c in h if c in rows[0]]
for name, sel in (("insert_set", lambda r: True), ("ambiguous", lambda r: r["is_ambiguous"] == "yes"), ("unambiguous", lambda r: r["is_ambiguous"] == "no")):
    with open(f"{I}/{name}.tsv", "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            if sel(r): f.write("\t".join(r[c] for c in cols) + "\n")
with open(f"{I}/unambiguous.fasta", "w") as f:
    for r in rows:
        if r["is_ambiguous"] == "no": f.write(f">{r['read_id']}\n{r['insert_sequence']}\n")
open(f"{I}/filter_log.txt", "w").write("\n".join(log) + "\n"); print("\n".join(log))

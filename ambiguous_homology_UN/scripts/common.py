"""Shared settings/helpers for the reviewer-3 ambiguous-junction analysis (OC43 and SARS-CoV-2)."""
import csv, os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # folder containing scripts/, input/, intermediate/, results/
DATASETS = {
    "OC43": dict(amb=ROOT + "/input/OC43_amb.txt", genome=ROOT + "/input/reference/OC43GFPfsWT.fasta"),
    "SC2": dict(amb=ROOT + "/input/SC2_amb.txt", genome=ROOT + "/input/reference/SC2_NC_045512.2.fasta"),
}
MIN_LEN, MIN_DIST = 11, 1

def allowed_mm(L):
    """Length-scaled mismatch rule (chance match <5%): 0 mm 11-12 nt, 1 mm 13-15, 2 mm 16-17, 3 mm 18+, never 4+."""
    return 0 if L <= 12 else 1 if L <= 15 else 2 if L <= 17 else 3

def paths(ds):
    i, r = f"{ROOT}/intermediate/{ds}", f"{ROOT}/results/{ds}"
    os.makedirs(i, exist_ok=True); os.makedirs(r, exist_ok=True)
    return i, r

def genome(ds):
    return "".join(l.strip().upper() for l in open(DATASETS[ds]["genome"]) if l[:1] != ">")

def revcomp(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]

def read_table(path):
    """Read a *_amb.txt table. The header row is found by its read_id cell wherever it sits (in the updated SC2 file it is the last line)."""
    rows = list(csv.reader(open(path), delimiter="\t"))
    hi = next(i for i, r in enumerate(rows) if r and r[0] == "read_id")
    h = [c if c else f"extra{i}" for i, c in enumerate(rows[hi])]   # SC2 file has an unnamed column
    return h, [dict(zip(h, r)) for i, r in enumerate(rows) if i != hi and r]

def shift(g, s, c):
    """total number of equivalent boundary placements - 1 (matching bases right + left of insertion at coord c)."""
    r = 0
    while r < len(s) and c + r < len(g) and s[r] == g[c + r]: r += 1
    l = 0
    while l < len(s) and c - l - 1 >= 0 and s[-l - 1] == g[c - l - 1]: l += 1
    return r + l

def rotations(g, s, c):
    out = {s}; t, cc = s, c
    for _ in range(len(s)):
        if t[0] != g[cc]: break
        t = t[1:] + t[0]; cc += 1; out.add(t)
    t, cc = s, c
    for _ in range(len(s)):
        if t[-1] != g[cc - 1]: break
        t = t[-1] + t[:-1]; cc -= 1; out.add(t)
    return sorted(out)

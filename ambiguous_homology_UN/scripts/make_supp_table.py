#!/usr/bin/env python3
"""Build the supplementary table from the result files (no hand-copied numbers).
Usage: make_supp_table.py -> results/supplementary_table.tsv and results/supplementary_table.xlsx"""
import re, os
import sys as _s
_s.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import ROOT
R = ROOT + "/results"; rows = []
def add(*r): rows.append(list(r))
for ds, name in (("OC43", "HCoV-OC43 WT"), ("SC2", "SARS-CoV-2 WT")):
    mh = open(f"{R}/{ds}/microhomology_summary.txt").read(); au = open(f"{R}/{ds}/anyU_summary.txt").read()
    n = int(re.search(r"(\d+) inserts \(>=", mh).group(1)); na = int(re.search(r"ambiguous per file: (\d+)", mh).group(1))
    add(name, "Inserts analysed (>=11 nt, single origin, non-tandem, mismatch rule)", "all", n, "")
    add(name, "Ambiguous junction site", "inserts", f"{na} ({100 * na / n:.1f}%)", f"unambiguous {n - na} ({100 * (n - na) / n:.1f}%)")
    m = {k: re.search(rf"{k}\s+n=\s*(\d+)\s+any shift ([\d.]+)%\s+>=2 ([\d.]+)%\s+>=3 ([\d.]+)%\s+>=5 ([\d.]+)%", mh).groups()
         for k in ("real", "genome-wide random null")}
    for i, lab in ((1, "Ambiguous (any shift)"), (3, ">=3 nt microhomology"), (4, ">=5 nt microhomology")):
        add(name, lab + " (% of all inserts)", "real", m["real"][i] + "%",
            f"same inserts at random genome-wide sites: {m['genome-wide random null'][i]}%")
    for blk, lab in (("AMBIGUOUS", "ambiguous"), ("UNAMBIGUOUS", "unambiguous")):
        b = re.search(rf"{ds} {blk} inserts.*?(?=\n\n|\Z)", au, re.S).group(0)
        k = re.search(r"n inserts=(\d+)\s+mean candidates=([\d.]+)", b).groups()
        for j, jn in (("T upstream of origin \\(5'\\)", "5' junction"), ("T last insert base \\(3'\\)", "3' junction")):
            v = {t: re.search(rf"any cand\. {j}\s+obs ([\d.]+)\s+null\({t}\) ([\d.]+)\+-([\d.]+)", b).groups() for t in ("genome-wide",)}
            add(name, f"U at the cut, at least one candidate placement ({jn})", f"{lab} (n={k[0]}, mean {k[1]} candidates)", f"{100 * float(v['genome-wide'][0]):.1f}%",
                f"null (candidate window moved to random genome-wide positions): {100 * float(v['genome-wide'][1]):.1f}%")
hdr = ["Dataset", "Measure", "Group", "Value", "Comparison"]
with open(f"{R}/supplementary_table.tsv", "w") as f:
    f.write("\t".join(hdr) + "\n" + "\n".join("\t".join(map(str, r)) for r in rows) + "\n")
try:
    import openpyxl
    wb = openpyxl.Workbook(); ws = wb.active; ws.title = "Supplementary table"; ws.append(hdr)
    for r in rows: ws.append(r)
    for c, w in zip("ABCDE", (16, 62, 44, 22, 80)): ws.column_dimensions[c].width = w
    wb.save(f"{R}/supplementary_table.xlsx")
except ImportError:
    print("openpyxl not available: wrote the .tsv only")
for r in rows: print(" | ".join(map(str, r)))

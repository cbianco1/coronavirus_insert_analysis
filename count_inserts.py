#!/usr/bin/env python3
"""
Deduplicate insertions by (insert_sequence, ref_coord_before_insertion)
and add a count column showing how many times each unique insertion was observed.
"""
import sys
import csv
from collections import Counter

def main():
    if len(sys.argv) != 3:
        print(f"Usage: {sys.argv[0]} input.tsv output.tsv", file=sys.stderr)
        sys.exit(1)

    infile, outfile = sys.argv[1], sys.argv[2]

    rows = []
    counts = Counter()
    first_occurrence = {}

    with open(infile, newline='') as fh:
        reader = csv.DictReader(fh, delimiter='\t')
        fieldnames = reader.fieldnames
        for row in reader:
            key = (row['insert_sequence'], row['ref_coord_before_insertion'])
            counts[key] += 1
            if key not in first_occurrence:
                first_occurrence[key] = row

    out_fields = fieldnames + ['count']
    with open(outfile, 'w', newline='') as fh:
        writer = csv.DictWriter(fh, fieldnames=out_fields, delimiter='\t')
        writer.writeheader()
        for key, row in first_occurrence.items():
            row['count'] = counts[key]
            writer.writerow(row)

    n_in = sum(counts.values())
    n_out = len(first_occurrence)
    print(f"Input rows:  {n_in}")
    print(f"Unique insertions: {n_out}")
    print(f"Collapsed:   {n_in - n_out}")

if __name__ == '__main__':
    main()

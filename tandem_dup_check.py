#!/usr/bin/env python3
"""
Check whether each insert is a tandem duplication of the reference sequence
immediately flanking the insertion site.

ref_coord_before_insertion is the 0-based coordinate written by getins.py:
after the last matched reference base, so ref[coord-1] is the last base
before the gap and ref[coord] is the first base after it.

An insert is called a tandem duplication ("yes") if it exactly matches either:
  - the reference sequence immediately upstream of the insertion site
    (ref[coord-len(insert):coord] == insert_sequence), or
  - the reference sequence immediately downstream of the insertion site
    (ref[coord:coord+len(insert)] == insert_sequence)

Adds a new "tandem" column (yes/no) to the input TSV.
"""
import sys
import csv


def read_fasta(fasta_file):
    seq = []
    with open(fasta_file) as f:
        for line in f:
            if line.startswith(">"):
                continue
            seq.append(line.strip())
    return "".join(seq).upper()


def is_tandem_duplication(insert_seq, ref_seq, coord):
    insert_len = len(insert_seq)

    upstream_start = coord - insert_len
    if upstream_start >= 0:
        if ref_seq[upstream_start:coord] == insert_seq:
            return True

    downstream_end = coord + insert_len
    if downstream_end <= len(ref_seq):
        if ref_seq[coord:downstream_end] == insert_seq:
            return True

    return False


def main():
    if len(sys.argv) != 4:
        print(f"Usage: {sys.argv[0]} input.tsv reference.fasta output.tsv", file=sys.stderr)
        sys.exit(1)

    tsv_file, fasta_file, out_file = sys.argv[1], sys.argv[2], sys.argv[3]

    ref_seq = read_fasta(fasta_file)

    n_total = 0
    n_tandem = 0

    with open(tsv_file, newline="") as fin, open(out_file, "w", newline="\n") as fout:
        reader = csv.DictReader(fin, delimiter="\t")
        out_fields = reader.fieldnames + ["tandem"]
        writer = csv.DictWriter(fout, fieldnames=out_fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()

        for row in reader:
            n_total += 1

            insert_seq = row["insert_sequence"].upper()
            coord = int(row["ref_coord_before_insertion"])

            tandem = is_tandem_duplication(insert_seq, ref_seq, coord)
            row["tandem"] = "yes" if tandem else "no"

            if tandem:
                n_tandem += 1

            writer.writerow(row)

    print(f"Total rows:        {n_total:,}")
    print(f"Tandem duplicates: {n_tandem:,} ({100 * n_tandem / n_total:.2f}%)")


if __name__ == "__main__":
    main()

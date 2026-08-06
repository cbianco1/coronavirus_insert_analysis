#!/usr/bin/env python3
"""
ambiguous_sites.py
==================
Identifies insertion sites where the boundary position is ambiguous due to
matching nucleotides between insert terminal bases and flanking genome sequence.

Two types of ambiguity:
  Right shift: insert prefix matches genome immediately AFTER insertion site
               (insert[:k] == genome[coord:coord+k])
               → the aligner could have placed the insertion k bases to the right

  Left shift:  insert suffix matches genome immediately BEFORE insertion site
               (insert[-k:] == genome[coord-k:coord])
               → the aligner could have placed the insertion k bases to the left

BWA left-aligns indels by default, so right-shift ambiguity is the most common
case (the true boundary may be further right than reported).

Input: output of ins_origins.py or rxxr_input.tsv (both accepted).
  Columns used: insert_sequence, ref_coord_before_insertion, position, insert_length
  Optional column: distance (used for filtering if present; computed if absent)

Distance is the gap between insertion destination (ref_coord_before_insertion)
and insertion origin (position from ins_origins.py).

Usage:
  python ambiguous_sites.py genome.fasta inserts.tsv [options]
"""

import argparse
import csv
import sys
from collections import Counter


# ---------------------------------------------------------------------------
# FASTA
# ---------------------------------------------------------------------------
def load_fasta(path: str) -> str:
    parts = []
    with open(path) as fh:
        for line in fh:
            if not line.startswith('>'):
                parts.append(line.strip().upper())
    return ''.join(parts)


# ---------------------------------------------------------------------------
# Ambiguity measurement
# ---------------------------------------------------------------------------
def measure_right_shift(insert_seq: str, genome: str, coord: int) -> int:
    """
    How many bases to the right the insertion could be shifted.
    Condition: insert[k] == genome[coord + k] for k = 0, 1, ...
    """
    ins  = insert_seq.upper()
    glen = len(genome)
    k    = 0
    while k < len(ins) and coord + k < glen:
        if ins[k] == genome[coord + k]:
            k += 1
        else:
            break
    return k


def measure_left_shift(insert_seq: str, genome: str, coord: int) -> int:
    """
    How many bases to the left the insertion could be shifted.
    Condition: insert[-(k+1)] == genome[coord - k - 1] for k = 0, 1, ...
    """
    ins    = insert_seq.upper()
    ins_len = len(ins)
    k       = 0
    while k < ins_len and coord - k - 1 >= 0:
        if ins[ins_len - k - 1] == genome[coord - k - 1]:
            k += 1
        else:
            break
    return k


# ---------------------------------------------------------------------------
# TSV loader
# ---------------------------------------------------------------------------
def load_rows(path: str, min_length: int, min_distance: int, max_distance,
              require_unique_origin: bool):
    """
    Yield dicts for each passing row. Computes distance if column is absent.
    """
    rows_loaded  = 0
    rows_skipped = 0

    with open(path) as fh:
        for line in fh:
            cols = line.rstrip('\n').split('\t')
            if cols[0] == 'read_id':
                header      = cols
                idx_coord   = header.index('ref_coord_before_insertion')
                idx_ins     = header.index('insert_sequence')
                idx_len     = header.index('insert_length')
                idx_pos     = header.index('position') if 'position' in header else None
                idx_dist    = header.index('distance') if 'distance' in header else None
                idx_strand  = header.index('strand_mapping') if 'strand_mapping' in header else None
                continue

            coord_str = cols[idx_coord].strip()
            len_str   = cols[idx_len].strip()
            ins_seq   = cols[idx_ins].strip().upper().replace('U', 'T')

            if not coord_str.isdigit() or not len_str.isdigit():
                rows_skipped += 1
                continue
            if int(len_str) < min_length:
                rows_skipped += 1
                continue

            coord = int(coord_str)

            # --- origin position ---
            pos_str = cols[idx_pos].strip() if idx_pos is not None else ''
            if require_unique_origin and pos_str not in ('', 'NA', 'duplicate', 'no_match'):
                origin = int(pos_str)
            elif not require_unique_origin and pos_str.lstrip('-').isdigit():
                origin = int(pos_str)
            else:
                origin = None

            # --- distance ---
            if idx_dist is not None:
                dist_str = cols[idx_dist].strip()
                distance = int(dist_str) if dist_str.lstrip('-').isdigit() else None
            elif origin is not None:
                # compute: ref_coord (0-based) vs position (1-based) → convert
                distance = abs(coord - (origin - 1))
            else:
                distance = None

            # --- distance filter ---
            if distance is None:
                rows_skipped += 1
                continue
            if distance < min_distance:
                rows_skipped += 1
                continue
            if max_distance is not None and distance > max_distance:
                rows_skipped += 1
                continue

            row = {c: cols[i] if i < len(cols) else '' for i, c in enumerate(header)}
            row['_coord']    = coord
            row['_ins_seq']  = ins_seq
            row['_ins_len']  = int(len_str)
            row['_distance'] = distance
            row['_origin']   = origin
            rows_loaded += 1
            yield row

    print(f"  Rows loaded  : {rows_loaded:,}", file=sys.stderr)
    print(f"  Rows skipped : {rows_skipped:,}", file=sys.stderr)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(
        description='Flag insertion sites where the boundary position is ambiguous.')
    parser.add_argument('genome',  help='Reference genome FASTA')
    parser.add_argument('tsv',     help='TSV from ins_origins.py or rxxr_input.tsv')
    parser.add_argument('--min-length',    type=int, default=1,
                        help='Minimum insert_length (default: 1)')
    parser.add_argument('--min-distance',  type=int, default=0,
                        help='Minimum distance from destination to origin (default: 0)')
    parser.add_argument('--max-distance',  type=int, default=None,
                        help='Maximum distance from destination to origin (default: no limit)')
    parser.add_argument('--require-unique-origin', action='store_true',
                        help='Skip rows where position is duplicate/NA/no_match')
    parser.add_argument('--ambiguous-only', action='store_true',
                        help='Output only rows with right_shift > 0 or left_shift > 0')
    parser.add_argument('-o', '--output', default='-',
                        help='Output TSV (default: stdout)')
    args = parser.parse_args()

    print(f"Loading genome : {args.genome}", file=sys.stderr)
    genome = load_fasta(args.genome)
    print(f"  Length       : {len(genome):,} bp", file=sys.stderr)

    print(f"Loading TSV    : {args.tsv}", file=sys.stderr)

    out_fh = open(args.output, 'w', newline='') if args.output != '-' else sys.stdout
    writer = None

    extra_cols = ['distance', 'right_shift', 'left_shift',
                  'is_ambiguous', 'right_matching_bases', 'left_matching_bases']

    n_total      = 0
    n_ambiguous  = 0
    shift_counts = Counter()

    for row in load_rows(args.tsv,
                         min_length=args.min_length,
                         min_distance=args.min_distance,
                         max_distance=args.max_distance,
                         require_unique_origin=args.require_unique_origin):

        coord   = row['_coord']
        ins_seq = row['_ins_seq']
        dist    = row['_distance']

        rs = measure_right_shift(ins_seq, genome, coord)
        ls = measure_left_shift(ins_seq, genome, coord)
        ambiguous = rs > 0 or ls > 0

        if args.ambiguous_only and not ambiguous:
            continue

        n_total += 1
        if ambiguous:
            n_ambiguous += 1
        if rs > 0:
            shift_counts[f'right_{rs}'] += 1
        if ls > 0:
            shift_counts[f'left_{ls}'] += 1

        # Build output row — original columns + new annotation columns
        if writer is None:
            orig_header = [c for c in row if not c.startswith('_')]
            # Remove distance if already in header (we'll recompute/confirm it)
            out_header = orig_header + [c for c in extra_cols if c not in orig_header]
            writer = csv.DictWriter(out_fh, fieldnames=out_header, delimiter='\t',
                                    extrasaction='ignore')
            writer.writeheader()

        right_bases = genome[coord:coord + rs] if rs > 0 else ''
        left_bases  = genome[coord - ls:coord] if ls > 0 else ''

        out_row = {k: v for k, v in row.items() if not k.startswith('_')}
        out_row['distance']             = dist
        out_row['right_shift']          = rs
        out_row['left_shift']           = ls
        out_row['is_ambiguous']         = 'yes' if ambiguous else 'no'
        out_row['right_matching_bases'] = right_bases
        out_row['left_matching_bases']  = left_bases

        writer.writerow(out_row)

    if args.output != '-':
        out_fh.close()

    # Summary
    pct = 100 * n_ambiguous / n_total if n_total else 0
    print(f"\n{'='*50}", file=sys.stderr)
    print(f"Total rows analysed : {n_total:,}", file=sys.stderr)
    print(f"Ambiguous sites     : {n_ambiguous:,}  ({pct:.1f}%)", file=sys.stderr)
    print(f"Unambiguous sites   : {n_total - n_ambiguous:,}  ({100-pct:.1f}%)", file=sys.stderr)
    if shift_counts:
        print(f"\nShift distribution:", file=sys.stderr)
        for key in sorted(shift_counts):
            print(f"  {key:>12} : {shift_counts[key]:,}", file=sys.stderr)
    print(f"{'='*50}", file=sys.stderr)


if __name__ == '__main__':
    main()

#!/usr/bin/env python3

import sys


def read_fasta(fasta_file):
    seq = []
    with open(fasta_file) as f:
        for line in f:
            if line.startswith(">"):
                continue
            seq.append(line.strip())
    return "".join(seq).upper()


def reverse_complement(seq):
    comp = {
        "A": "T",
        "T": "A",
        "C": "G",
        "G": "C",
        "N": "N"
    }
    return "".join(comp.get(base, "N") for base in reversed(seq.upper()))


def count_mismatches(s1, s2, max_mismatches):
    mismatches = 0

    for a, b in zip(s1, s2):
        if a != b:
            mismatches += 1
            if mismatches > max_mismatches:
                return mismatches

    return mismatches


def find_matches_at_level(query_seq, ref_seq, mismatch_level):
    matches = []
    L = len(query_seq)

    for i in range(len(ref_seq) - L + 1):
        window = ref_seq[i:i + L]

        mismatches = count_mismatches(
            query_seq,
            window,
            mismatch_level
        )

        if mismatches <= mismatch_level:
            matches.append((i, mismatches))

    return matches


def prioritized_search(query_seq, ref_seq, max_mismatches=4):
    for level in range(max_mismatches + 1):
        matches = find_matches_at_level(
            query_seq,
            ref_seq,
            level
        )

        if matches:
            return matches, level

    return [], None


def determine_strand(pos_matches, pos_level,
                     neg_matches, neg_level):

    if not pos_matches and not neg_matches:
        return "neither"

    if pos_matches and not neg_matches:
        return "positive_strand"

    if neg_matches and not pos_matches:
        return "negative_strand"

    # Both strands have matches.
    # Use the strand with the better (lower) mismatch level.
    if pos_level < neg_level:
        return "positive_strand"

    if neg_level < pos_level:
        return "negative_strand"

    # Same best mismatch level on both strands.
    return "both_strands"


def process_tsv(tsv_file, ref_seq):

    with open(tsv_file) as f:

        # Skip input header
        next(f, None)

        print("\t".join([
            "read_id",
            "full_sequence",
            "insert_sequence",
            "ref_coord_before_insertion",
            "mismatches",
            "position",
            "insert_length",
            "strand_mapping"
        ]))

        for line in f:
            line = line.rstrip("\n")

            if not line:
                continue

            cols = line.split("\t")

            if len(cols) < 4:
                continue

            read_id, full_seq, insert_seq, ref_coord = cols[:4]

            insert_seq = insert_seq.upper()
            insert_len = len(insert_seq)

            rc_insert = reverse_complement(insert_seq)

            pos_matches, pos_level = prioritized_search(
                insert_seq,
                ref_seq,
                max_mismatches=4
            )

            neg_matches, neg_level = prioritized_search(
                rc_insert,
                ref_seq,
                max_mismatches=4
            )

            strand_mapping = determine_strand(
                pos_matches, pos_level,
                neg_matches, neg_level
            )

            #
            # Choose best strand for reporting
            #
            best_matches = []
            best_level = None

            if pos_matches and neg_matches:
                if pos_level < neg_level:
                    best_matches = pos_matches
                    best_level = pos_level

                elif neg_level < pos_level:
                    best_matches = neg_matches
                    best_level = neg_level

                else:
                    best_matches = pos_matches + neg_matches
                    best_level = pos_level

            elif pos_matches:
                best_matches = pos_matches
                best_level = pos_level

            elif neg_matches:
                best_matches = neg_matches
                best_level = neg_level

            if not best_matches:
                mismatch_col = "no_match"
                position_col = "NA"

            elif len(best_matches) > 1:
                mismatch_col = str(best_level)
                position_col = "duplicate"

            else:
                pos, mismatches = best_matches[0]
                mismatch_col = str(mismatches)
                position_col = str(pos + 1)  # 1-based coordinate

            print("\t".join(
                cols +
                [
                    mismatch_col,
                    position_col,
                    str(insert_len),
                    strand_mapping
                ]
            ))


def main():

    if len(sys.argv) != 3:
        print(
            "Usage: python script.py input.tsv reference.fasta"
        )
        sys.exit(1)

    tsv_file = sys.argv[1]
    fasta_file = sys.argv[2]

    ref_seq = read_fasta(fasta_file)

    process_tsv(
        tsv_file,
        ref_seq
    )


if __name__ == "__main__":
    main()

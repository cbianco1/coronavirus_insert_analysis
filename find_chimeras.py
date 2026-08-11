#!/usr/bin/env python3

import sys


def read_fasta(fasta_file):
    seq = []
    with open(fasta_file) as f:
        for line in f:
            if line.startswith(">"):
                continue
            seq.append(line.strip())
    return "".join(seq)


def reverse_complement(seq):
    comp = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
    return seq.translate(comp)[::-1]


def find_longest_prefix_match(insert_seq, ref_seq, rc_ref_seq):
    L = len(insert_seq)

    for length in range(L, 0, -1):
        prefix = insert_seq[:length]

        matches = []

        for orientation, genome in [("+", ref_seq), ("-", rc_ref_seq)]:
            positions = []

            for i in range(len(genome) - length + 1):
                if genome[i:i + length] == prefix:
                    positions.append(i + 1)

            if positions:
                matches.append(
                    (
                        prefix,
                        length,
                        positions[0] if len(positions) == 1 else "duplicate",
                        orientation,
                    )
                )

        if len(matches) == 1:
            return matches[0]

        if len(matches) > 1:
            return prefix, length, "duplicate", "mixed"

    return "NA", 0, "NA", "NA"


def find_longest_suffix_match(insert_seq, ref_seq, rc_ref_seq):
    L = len(insert_seq)

    for length in range(L, 0, -1):
        suffix = insert_seq[-length:]

        matches = []

        for orientation, genome in [("+", ref_seq), ("-", rc_ref_seq)]:
            positions = []

            for i in range(len(genome) - length + 1):
                if genome[i:i + length] == suffix:
                    positions.append(i + 1)

            if positions:
                matches.append(
                    (
                        suffix,
                        length,
                        positions[0] if len(positions) == 1 else "duplicate",
                        orientation,
                    )
                )

        if len(matches) == 1:
            return matches[0]

        if len(matches) > 1:
            return suffix, length, "duplicate", "mixed"

    return "NA", 0, "NA", "NA"


def find_perfect_match(seq, ref_seq, rc_ref_seq):
    if not seq:
        return "NA", 0, "NA", "NA"

    L = len(seq)
    matches = []

    for orientation, genome in [("+", ref_seq), ("-", rc_ref_seq)]:
        positions = []

        for i in range(len(genome) - L + 1):
            if genome[i:i + L] == seq:
                positions.append(i + 1)

        if positions:
            matches.append(
                (
                    seq,
                    L,
                    positions[0] if len(positions) == 1 else "duplicate",
                    orientation,
                )
            )

    if len(matches) == 0:
        return "NA", 0, "NA", "NA"
    elif len(matches) == 1:
        return matches[0]
    else:
        return seq, L, "duplicate", "mixed"


def evaluate_split(insert_seq, ref_seq, rc_ref_seq, direction="left"):
    """
    Returns:
        5_prime_seq, 5_prime_len, 5_prime_pos, 5_prime_orientation,
        3_prime_seq, 3_prime_len, 3_prime_pos, 3_prime_orientation,
        total_length
    """

    if direction == "left":
        (
            five_seq,
            five_len,
            five_pos,
            five_orient,
        ) = find_longest_prefix_match(insert_seq, ref_seq, rc_ref_seq)

        if five_len == 0:
            return None

        remainder = insert_seq[five_len:]

    else:  # right-first
        (
            five_seq,
            five_len,
            five_pos,
            five_orient,
        ) = find_longest_suffix_match(insert_seq, ref_seq, rc_ref_seq)

        if five_len == 0:
            return None

        remainder = insert_seq[:-five_len]

    (
        three_seq,
        three_len,
        three_pos,
        three_orient,
    ) = find_perfect_match(remainder, ref_seq, rc_ref_seq)

    if three_len == 0 and remainder:
        return None

    return (
        five_seq,
        five_len,
        five_pos,
        five_orient,
        three_seq,
        three_len,
        three_pos,
        three_orient,
        five_len + three_len,
    )


def process_tsv(tsv_file, ref_seq, rc_ref_seq):
    with open(tsv_file) as f:
        header = f.readline().rstrip("\n")

        print(
            "\t".join(
                [
                    header,
                    "5_prime_seq",
                    "5_prime_len",
                    "5_prime_pos",
                    "5_prime_orientation",
                    "3_prime_seq",
                    "3_prime_len",
                    "3_prime_pos",
                    "3_prime_orientation",
                ]
            )
        )

        for line in f:
            line = line.rstrip("\n")

            if not line:
                continue

            cols = line.split("\t")

            if len(cols) < 3:
                continue

            insert_seq = cols[2]

            left_result = evaluate_split(
                insert_seq, ref_seq, rc_ref_seq, "left"
            )

            right_result = evaluate_split(
                insert_seq, ref_seq, rc_ref_seq, "right"
            )

            best = None

            if left_result and right_result:
                best = (
                    left_result
                    if left_result[-1] >= right_result[-1]
                    else right_result
                )
            elif left_result:
                best = left_result
            elif right_result:
                best = right_result

            if not best:
                print(
                    "\t".join(
                        cols
                        + [
                            "NA",
                            "0",
                            "NA",
                            "NA",
                            "NA",
                            "0",
                            "NA",
                            "NA",
                        ]
                    )
                )
                continue

            (
                five_seq,
                five_len,
                five_pos,
                five_orient,
                three_seq,
                three_len,
                three_pos,
                three_orient,
                _,
            ) = best

            print(
                "\t".join(
                    cols
                    + [
                        str(five_seq),
                        str(five_len),
                        str(five_pos),
                        str(five_orient),
                        str(three_seq),
                        str(three_len),
                        str(three_pos),
                        str(three_orient),
                    ]
                )
            )


def main():
    if len(sys.argv) != 3:
        print("Usage: python script.py input.tsv reference.fasta")
        sys.exit(1)

    tsv_file = sys.argv[1]
    fasta_file = sys.argv[2]

    ref_seq = read_fasta(fasta_file)
    rc_ref_seq = reverse_complement(ref_seq)

    process_tsv(tsv_file, ref_seq, rc_ref_seq)


if __name__ == "__main__":
    main()

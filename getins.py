import pysam
import csv
import sys

def find_large_insertions(input_bam, output_csv, min_insertion=2):
    samfile = pysam.AlignmentFile(input_bam, "rb")

    with open(output_csv, "w", newline="") as csvfile:
        writer = csv.writer(csvfile, delimiter="\t")
        
        # header
        writer.writerow([
            "read_id",
            "full_sequence",
            "insert_sequence",
            "ref_coord_before_insertion"
        ])

        for read in samfile.fetch():
            if read.is_unmapped:
                continue

            cigartuples = read.cigartuples
            if cigartuples is None:
                continue

            ref_pos = read.reference_start  # 0-based
            read_pos = 0

            for op, length in cigartuples:
                # CIGAR operations:
                # 0 = M, 1 = I, 2 = D, 3 = N, 4 = S, 5 = H, etc.

                if op == 0:  # match/mismatch
                    ref_pos += length
                    read_pos += length

                elif op == 1:  # insertion
                    if length >= min_insertion:
                        insertion_seq = read.query_sequence[read_pos:read_pos + length]

                        writer.writerow([
                            read.query_name,
                            read.query_sequence,
                            insertion_seq,
                            ref_pos  # position BEFORE insertion
                        ])
                    read_pos += length

                elif op == 2 or op == 3:  # deletion or skipped region
                    ref_pos += length

                elif op == 4:  # soft clip
                    read_pos += length

                elif op == 5:  # hard clip
                    continue

    samfile.close()


if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("Usage: python script.py <input.bam> <output.tsv>")
        sys.exit(1)

    input_bam = sys.argv[1]
    output_csv = sys.argv[2]

    find_large_insertions(input_bam, output_csv)

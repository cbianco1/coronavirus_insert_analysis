import sys
from itertools import combinations, product

# python kmer.py genome.fasta 10,12 1 results.tsv

BASES = ['A', 'C', 'G', 'T']


def read_fasta_sequence(fasta_file):
    seq = []
    with open(fasta_file, 'r') as f:
        for line in f:
            if not line.startswith(">"):
                seq.append(line.strip().upper())
    return "".join(seq)


def reverse_complement(seq):
    comp = str.maketrans("ACGT", "TGCA")
    return seq.translate(comp)[::-1]


def generate_neighbors(kmer, m):
    """Generate all k-mers within <= m mismatches"""
    neighbors = {kmer}
    k = len(kmer)

    for dist in range(1, m + 1):
        for positions in combinations(range(k), dist):
            for replacements in product(BASES, repeat=dist):

                kmer_list = list(kmer)
                valid = True

                for pos, base in zip(positions, replacements):
                    if kmer[pos] == base:
                        valid = False
                        break

                    kmer_list[pos] = base

                if valid:
                    neighbors.add("".join(kmer_list))

    return neighbors


def main():

    if len(sys.argv) != 5:
        print(
            "Usage: python kmer.py "
            "<fasta_file> <k_list> <mismatches> <output.tsv>"
        )
        sys.exit(1)

    fasta_file = sys.argv[1]
    k_list = list(map(int, sys.argv[2].split(",")))
    m = int(sys.argv[3])
    output_file = sys.argv[4]

    sequence = read_fasta_sequence(fasta_file)
    rev_sequence = reverse_complement(sequence)

    with open(output_file, "w") as out:

        out.write(
            "k\tmismatches\tcovered_kmers\tpossible_kmers\tprobability\n"
        )

        for k in k_list:

            covered = set()

            for strand in (sequence, rev_sequence):

                for i in range(len(strand) - k + 1):

                    kmer = strand[i:i+k]

                    if "N" in kmer:
                        continue

                    covered.update(generate_neighbors(kmer, m))

            total_possible = 4 ** k
            prob = len(covered) / total_possible

            out.write(
                f"{k}\t{m}\t{len(covered)}\t"
                f"{total_possible}\t{prob:.6e}\n"
            )


if __name__ == "__main__":
    main()

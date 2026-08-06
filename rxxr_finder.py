#!/usr/bin/env python3
"""
rxxr_finder.py
Find RNA insertions that create RXXR furin cleavage site motifs within CDS regions.

Usage:
    python rxxr_finder.py insertions.tsv genome.fasta annotations.bed [-o out.tsv]

The BED file is expected to have GFF-style extra columns:
    col0: chrom  col1: start(0-based)  col2: end  col3: .  col4: .
    col5: strand  col6: source  col7: feature_type  col8: frame  col9: attributes

Only features with feature_type == 'CDS' are used.
All input rows are written to output; CDS/RXXR analysis is reported in added columns.
"""

import argparse
import csv
import re
import sys
from dataclasses import dataclass
from typing import Optional

# ---------------------------------------------------------------------------
# Genetic code (NCBI table 1)
# ---------------------------------------------------------------------------
_CODON_TABLE = {
    'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L',
    'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L',
    'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M',
    'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V',
    'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S',
    'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
    'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
    'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
    'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*',
    'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',
    'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K',
    'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
    'TGT': 'C', 'TGC': 'C', 'TGA': '*', 'TGG': 'W',
    'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
    'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R',
    'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G',
}


def translate(seq: str) -> str:
    seq = seq.upper()
    aas = []
    for i in range(0, len(seq) - 2, 3):
        aas.append(_CODON_TABLE.get(seq[i:i+3], '?'))
    return ''.join(aas)


def reverse_complement(seq: str) -> str:
    comp = str.maketrans('ACGTacgt', 'TGCAtgca')
    return seq.translate(comp)[::-1]


# ---------------------------------------------------------------------------
# FASTA parser
# ---------------------------------------------------------------------------
def parse_fasta(path: str) -> dict[str, str]:
    seqs: dict[str, str] = {}
    current_id: Optional[str] = None
    parts: list[str] = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith('>'):
                if current_id is not None:
                    seqs[current_id] = ''.join(parts)
                current_id = line[1:].split()[0]
                parts = []
            else:
                parts.append(line.upper())
    if current_id is not None:
        seqs[current_id] = ''.join(parts)
    return seqs


# ---------------------------------------------------------------------------
# BED / GFF-BED parser
# ---------------------------------------------------------------------------
def _parse_attributes(attr_str: str) -> dict[str, str]:
    """Parse GFF3-style attributes: key=value;key=value..."""
    attrs: dict[str, str] = {}
    for part in attr_str.split(';'):
        part = part.strip()
        if '=' in part:
            k, v = part.split('=', 1)
            attrs[k.strip()] = v.strip()
    return attrs


@dataclass
class CdsFeature:
    chrom: str
    start: int        # 0-based inclusive
    end: int          # 0-based exclusive
    strand: str       # '+', '-', or '.'
    frame: int        # GFF frame: bases to skip at start to reach first codon
    gene: str         # gene name extracted from attributes
    product: str      # product description
    feature_id: str   # ID from attributes

    def contains(self, pos_0based: int) -> bool:
        return self.start <= pos_0based < self.end

    def label(self) -> str:
        name = self.gene or self.product or self.feature_id or '.'
        return f"{name}:{self.chrom}:{self.start+1}-{self.end}({self.strand})"


def _parse_bed_file(path: str) -> list[tuple]:
    """Return raw parsed BED rows as (chrom, start, end, strand, feature_type, frame, attrs)."""
    rows = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if not line or line.startswith('#') or line.startswith('track') or line.startswith('browser'):
                continue
            cols = line.split('\t')
            if len(cols) < 3:
                continue
            chrom = cols[0]
            start = int(cols[1])
            end = int(cols[2])
            strand = cols[5] if len(cols) > 5 else '+'
            feature_type = cols[7] if len(cols) > 7 else 'unknown'
            frame = int(cols[8]) if len(cols) > 8 and cols[8] in ('0', '1', '2') else 0
            attrs = _parse_attributes(cols[9]) if len(cols) > 9 else {}
            rows.append((chrom, start, end, strand, feature_type, frame, attrs))
    return rows


def parse_bed_cds(path: str) -> list[CdsFeature]:
    """Return only CDS features from the BED file."""
    features: list[CdsFeature] = []
    for chrom, start, end, strand, feature_type, frame, attrs in _parse_bed_file(path):
        if feature_type != 'CDS':
            continue
        features.append(CdsFeature(
            chrom=chrom, start=start, end=end,
            strand=strand, frame=frame,
            gene=attrs.get('gene', ''),
            product=attrs.get('product', ''),
            feature_id=attrs.get('ID', ''),
        ))
    return features


def parse_bed_utrs(path: str) -> list[tuple[str, int, int, str]]:
    """Return (label, chrom, start, end) for 5'/3' UTR features."""
    utrs = []
    for chrom, start, end, strand, feature_type, frame, attrs in _parse_bed_file(path):
        if feature_type == 'five_prime_UTR':
            utrs.append(("5' UTR", chrom, start, end))
        elif feature_type == 'three_prime_UTR':
            utrs.append(("3' UTR", chrom, start, end))
    return utrs


def find_cds_hits(coord_0based: int, chrom: str, features: list[CdsFeature]) -> list[CdsFeature]:
    return [f for f in features if f.chrom == chrom and f.contains(coord_0based)]


# ---------------------------------------------------------------------------
# RXXR motif search (overlapping)
# ---------------------------------------------------------------------------
def find_rxxr_motifs(peptide: str) -> list[tuple[int, str]]:
    """Return [(start_0based, motif_str)] for all RXXR matches (overlapping)."""
    return [(m.start(), m.group(1)) for m in re.finditer(r'(?=(R[A-Z]{2}R))', peptide)]


# ---------------------------------------------------------------------------
# Core per-row logic
# ---------------------------------------------------------------------------
def process_row(row: dict, genome: dict[str, str], cds_features: list[CdsFeature]) -> dict:
    result = dict(row)
    result['annotation'] = 'not_in_cds'
    result['creates_rxxr'] = 'N/A'
    result['rxxr_motif'] = ''

    coord = int(row['ref_coord_before_insertion'])  # 0-based (from pysam)
    insert_seq = row['insert_sequence'].upper().replace('U', 'T')
    insert_len = len(insert_seq)

    # Validate insert_length matches actual sequence
    reported_len = int(row['insert_length'])
    if reported_len != insert_len:
        print(f"  Warning: insert_length={reported_len} but len(insert_sequence)={insert_len} "
              f"for read {row['read_id']} — using actual length", file=sys.stderr)

    # Step 1: find CDS features containing this coordinate (both are 0-based)
    chrom = next(iter(genome))
    hits = find_cds_hits(coord, chrom, cds_features)

    if not hits:
        result['annotation'] = 'not_in_cds'
        result['creates_rxxr'] = 'N/A'
        return result

    # Annotate with all overlapping CDS features
    result['annotation'] = ';'.join(f.label() for f in hits)

    # Step 2: in-frame check (insert must not shift reading frame)
    if insert_len % 3 != 0:
        result['creates_rxxr'] = 'not_in_frame'
        return result

    # Analyze against each overlapping CDS; collect any RXXR hits
    rxxr_found: list[str] = []
    stop_codon_flag = False
    out_of_range_flag = False

    for feature in hits:
        if feature.chrom not in genome:
            continue

        genome_seq = genome[feature.chrom]
        cds_start_0 = feature.start
        cds_end_0 = feature.end

        if cds_end_0 > len(genome_seq):
            out_of_range_flag = True
            continue

        # Extract CDS nucleotide sequence, respecting strand
        cds_nt = genome_seq[cds_start_0:cds_end_0]
        if feature.strand == '-':
            cds_nt = reverse_complement(cds_nt)
            # On minus strand: coord is 0-based on fwd strand; map to position from 5'-end of gene
            pos_in_cds_raw = cds_end_0 - coord  # position from 5'-end of gene (rc)
            insert_oriented = reverse_complement(insert_seq)
        else:
            pos_in_cds_raw = coord - cds_start_0  # 0-based offset into CDS nt seq
            insert_oriented = insert_seq

        # Apply GFF frame offset: the reading frame starts at frame bases in from cds_nt start
        frame = feature.frame
        pos_in_reading_frame = pos_in_cds_raw - frame  # position relative to reading frame start

        if pos_in_reading_frame < 0 or pos_in_reading_frame > len(cds_nt) - frame:
            out_of_range_flag = True
            continue

        # Build modified CDS (insert into the raw cds_nt at pos_in_cds_raw)
        modified_nt = cds_nt[:pos_in_cds_raw] + insert_oriented + cds_nt[pos_in_cds_raw:]

        # Translate both original and modified, skipping frame-offset bases
        original_peptide = translate(cds_nt[frame:])
        modified_peptide = translate(modified_nt[frame:])

        # Identify the amino acid range affected by the insertion
        # (all AAs that include any inserted nucleotide, including hybrid boundary codons)
        first_affected_aa = pos_in_reading_frame // 3
        last_affected_aa = (pos_in_reading_frame + insert_len - 1) // 3

        affected_peptide = modified_peptide[first_affected_aa:last_affected_aa + 1]

        # Step 3: reject if a stop codon appears in the affected region
        if '*' in affected_peptide:
            stop_codon_flag = True
            continue

        # Step 4: find RXXR motifs in modified peptide that overlap the affected region
        for motif_start, motif_seq in find_rxxr_motifs(modified_peptide):
            motif_end = motif_start + 4  # exclusive
            if motif_start <= last_affected_aa and motif_end > first_affected_aa:
                rxxr_found.append(motif_seq)

    if rxxr_found:
        result['creates_rxxr'] = 'yes'
        result['rxxr_motif'] = ','.join(sorted(set(rxxr_found)))
    elif stop_codon_flag:
        result['creates_rxxr'] = 'stop_codon_introduced'
    elif out_of_range_flag:
        result['creates_rxxr'] = 'coord_out_of_range'
    else:
        result['creates_rxxr'] = 'no'

    return result


# ---------------------------------------------------------------------------
# Genome plot
# ---------------------------------------------------------------------------
def _assign_rows(features: list[CdsFeature]) -> list[int]:
    """Greedy row assignment so overlapping CDS rectangles don't collide."""
    assigned: list[tuple[int, CdsFeature]] = []
    rows: list[int] = []
    for feat in features:
        row = 0
        while any(r == row and feat.start < a.end and feat.end > a.start
                  for r, a in assigned):
            row += 1
        assigned.append((row, feat))
        rows.append(row)
    return rows


def make_genome_plot(rxxr_hits: list[tuple[int, str, str]],
                     cds_features: list[CdsFeature],
                     utr_features: list[tuple[str, int, int, str]],
                     genome_length: int,
                     output_path: str) -> None:
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        import matplotlib.patches as mpatches
    except ImportError:
        print('matplotlib not installed — skipping plot (pip install matplotlib)', file=sys.stderr)
        return

    # Color palette — one color per unique gene
    palette = ['#e41a1c', '#377eb8', '#4daf4a', '#984ea3', '#ff7f00',
               '#a65628', '#f781bf', '#999999', '#66c2a5', '#fc8d62',
               '#8da0cb', '#e78ac3', '#ffd92f']
    unique_genes = list(dict.fromkeys(
        f.gene or f.feature_id or 'unknown' for f in cds_features
    ))
    gene_color = {g: palette[i % len(palette)] for i, g in enumerate(unique_genes)}

    rows = _assign_rows(cds_features)
    max_row = max(rows, default=0)

    gene_h = 0.18          # rectangle height
    row_gap = 0.28         # vertical spacing between gene rows
    backbone_y = 0.0
    gene_y0 = -0.22        # y-centre of row 0 (below backbone)
    hit_top = 0.55         # top of insertion tick lines

    fig_h = 3.5 + max_row * 0.3
    fig, ax = plt.subplots(figsize=(16, fig_h))

    # Genome backbone
    ax.plot([0, genome_length], [backbone_y, backbone_y],
            color='#222222', lw=1.5, zorder=3)

    # Genome boundary markers (vertical lines at 5' and 3' ends)
    for x, label, ha in [(0, "5'", 'right'), (genome_length, "3'", 'left')]:
        ax.axvline(x, color='#444444', lw=1.0, ls='--', alpha=0.6, zorder=1)
        ax.text(x + (80 if ha == 'left' else -80), hit_top + 0.08, label,
                ha=ha, va='bottom', fontsize=8, color='#444444')

    # UTR blocks (drawn at row 0 level, light grey)
    for label, chrom, start, end, in utr_features:
        yc = gene_y0
        rect = mpatches.Rectangle(
            (start, yc - gene_h / 2),
            end - start, gene_h,
            facecolor='#bbbbbb', edgecolor='white', linewidth=0.4,
            alpha=0.9, zorder=2,
        )
        ax.add_patch(rect)
        ax.text((start + end) / 2, yc, label,
                ha='center', va='center', fontsize=6, color='#333333', zorder=4)

    # CDS rectangles
    for feat, row in zip(cds_features, rows):
        gene = feat.gene or feat.feature_id or 'unknown'
        color = gene_color[gene]
        yc = gene_y0 - row * row_gap

        rect = mpatches.Rectangle(
            (feat.start, yc - gene_h / 2),
            feat.end - feat.start, gene_h,
            facecolor=color, edgecolor='white', linewidth=0.4,
            alpha=0.88, zorder=2,
        )
        ax.add_patch(rect)

        # Label only if the rectangle is wide enough to hold text
        if (feat.end - feat.start) > genome_length * 0.025:
            ax.text((feat.start + feat.end) / 2, yc, gene,
                    ha='center', va='center', fontsize=7,
                    color='white', fontweight='bold', zorder=4)

    # RXXR insertion tick lines — all black
    for coord, gene, motif in rxxr_hits:
        ax.plot([coord, coord], [backbone_y, hit_top],
                color='black', lw=0.9, alpha=0.8, zorder=5)

    # Axes
    gene_y_min = gene_y0 - max_row * row_gap - gene_h / 2
    ax.set_xlim(-500, genome_length + 500)
    ax.set_ylim(gene_y_min - 0.1, hit_top + 0.25)
    ax.set_xlabel('Genome position (nt)', fontsize=10)
    ax.set_title(
        f'RXXR motif-creating insertions — {len(rxxr_hits)} sites',
        fontsize=11, pad=8,
    )
    ax.set_yticks([])
    for spine in ('left', 'right', 'top'):
        ax.spines[spine].set_visible(False)

    plt.tight_layout()
    plt.savefig(output_path, dpi=150, bbox_inches='tight')
    plt.close()
    print(f'Plot saved to {output_path}', file=sys.stderr)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(
        description='Identify insertions that create RXXR furin cleavage site motifs in CDS regions.',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument('tsv', help='Input TSV with insertion data')
    parser.add_argument('fasta', help='Reference genome FASTA')
    parser.add_argument('bed', help='Genome annotation BED file (GFF-derived with feature type in col 7)')
    parser.add_argument('-o', '--output', default='-', help='Output TSV (default: stdout)')
    parser.add_argument('--plot', metavar='FILE',
                        help='Save a genome map of RXXR sites to this file (e.g. sites.png)')
    args = parser.parse_args()

    print('Loading genome...', file=sys.stderr)
    genome = parse_fasta(args.fasta)
    chrom = next(iter(genome))
    genome_length = len(genome[chrom])
    print(f'  {chrom}: {genome_length} bp', file=sys.stderr)

    print('Loading CDS annotations...', file=sys.stderr)
    cds_features = parse_bed_cds(args.bed)
    utr_features = parse_bed_utrs(args.bed)
    print(f'  {len(cds_features)} CDS features loaded', file=sys.stderr)

    out_fields = [
        'read_id', 'full_sequence', 'insert_sequence',
        'ref_coord_before_insertion', 'mismatches', 'position', 'insert_length',
        'strand_mapping', 'count', 'annotation', 'creates_rxxr', 'rxxr_motif',
    ]

    out_handle = open(args.output, 'w', newline='') if args.output != '-' else sys.stdout
    writer = csv.DictWriter(out_handle, fieldnames=out_fields, delimiter='\t', extrasaction='ignore')
    writer.writeheader()

    processed = 0
    rxxr_hits: list[tuple[int, str, str]] = []  # (coord, gene, motif) for plot

    with open(args.tsv, newline='') as fh:
        reader = csv.DictReader(fh, delimiter='\t')
        for row in reader:
            result = process_row(row, genome, cds_features)
            writer.writerow(result)
            processed += 1
            if processed % 500 == 0:
                print(f'  {processed} rows processed...', file=sys.stderr)

            if result['creates_rxxr'] == 'yes' and args.plot:
                coord = int(result['ref_coord_before_insertion'])
                gene = result['annotation'].split(':')[0]
                rxxr_hits.append((coord, gene, result['rxxr_motif']))

    if args.output != '-':
        out_handle.close()

    print(f'Done. {processed} rows written.', file=sys.stderr)

    if args.plot:
        make_genome_plot(rxxr_hits, cds_features, utr_features, genome_length, args.plot)


if __name__ == '__main__':
    main()

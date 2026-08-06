#!/usr/bin/env python3
"""
circos_chimera.py — Circos-style chord plot of chimeric insertions.

Each insertion row contributes >=1 DONOR fragment(s) (sourced from anywhere in the
genome) joined and inserted at a single ACCEPTOR / destination site. The plot draws
the genome as an annotated ring (from a BED of ORFs) and one chord per donor,
running donor -> acceptor, colored by donor region.

Inputs
------
  bed    : gene/ORF annotation. Tab-separated BED (0-based, half-open):
           chrom  start  end  name  [score  strand  ...  itemRgb]
  fasta  : genome FASTA. Only the chromosome LENGTH is used (defines the ring).
  tsv    : one row per insertion. Donor column(s) + one acceptor column.
           e.g.  donor1  donor2  acceptor

Coordinates in the TSV are treated as 1-based by default (--coord-base).

Dependencies: numpy, matplotlib only.

Example
-------
  python circos_chimera.py orfs.bed genome.fasta insertions.tsv \\
      --donor-cols donor1,donor2 --acceptor-col acceptor -o circos.png
"""

import argparse
import csv
import sys
from collections import defaultdict

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.path import Path
from matplotlib.patches import PathPatch, Wedge, Patch

# --- a colorblind-friendly qualitative palette for genes ----------------------
PALETTE = ["#4e79a7", "#59a14f", "#e15759", "#b07aa1", "#edc948", "#f28e2b",
           "#76b7b2", "#ff9da7", "#9c755f", "#bab0ac", "#86bcb6", "#d37295"]
C_DONOR, C_ACCEPT = "#2c6e9b", "#c44536"


# =============================================================================
# input parsing
# =============================================================================
def parse_fasta_lengths(path):
    """Return {record_name: length}. Minimal FASTA parser (no deps)."""
    lengths, name, n = {}, None, 0
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    lengths[name] = n
                name = line[1:].split()[0]
                n = 0
            else:
                n += len(line.strip())
        if name is not None:
            lengths[name] = n
    if not lengths:
        sys.exit("ERROR: no sequences found in FASTA: %s" % path)
    return lengths


def parse_bed(path):
    """Return list of dicts: chrom,start(1-based),end,name,rgb(optional)."""
    genes = []
    with open(path) as fh:
        for ln, raw in enumerate(fh, 1):
            if not raw.strip() or raw.startswith(("#", "track", "browser")):
                continue
            f = raw.rstrip("\n").split("\t")
            if len(f) < 3:
                sys.exit("ERROR: BED line %d has <3 columns: %r" % (ln, raw))
            chrom = f[0]
            start = int(f[1]) + 1          # BED 0-based half-open -> 1-based incl
            end = int(f[2])
            name = f[3] if len(f) > 3 and f[3] not in (".", "") else "feat%d" % ln
            rgb = None
            if len(f) >= 9 and "," in f[8]:
                try:
                    r, g, b = (int(v) for v in f[8].split(","))
                    rgb = (r / 255, g / 255, b / 255)
                except ValueError:
                    rgb = None
            genes.append(dict(chrom=chrom, start=start, end=end, name=name, rgb=rgb))
    if not genes:
        sys.exit("ERROR: no features parsed from BED: %s" % path)
    return genes


def _resolve_cols(header, spec):
    """spec is comma-separated names or 0-based indices. Return list of indices."""
    out = []
    for tok in spec.split(","):
        tok = tok.strip()
        if header and tok in header:
            out.append(header.index(tok))
        else:
            try:
                out.append(int(tok))
            except ValueError:
                sys.exit("ERROR: column %r not found in header and is not an "
                         "integer index. Header=%s" % (tok, header))
    return out


def read_insertions(path, donor_spec, acceptor_spec, coord_base, has_header):
    """Return list of (donors=[int,...], acceptor=int). Skips/junk-reports bad rows."""
    with open(path) as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    rows = [r for r in rows if r and not r[0].startswith("#")]
    if not rows:
        sys.exit("ERROR: no data rows in TSV: %s" % path)

    # header auto-detection: if first row's target cols are non-integer, it's a header
    header = None
    if has_header is None:
        probe = rows[0]
        try:
            int(probe[int(donor_spec.split(",")[0])] if donor_spec.split(",")[0]
                .lstrip("-").isdigit() else probe[0])
            has_header = False
        except (ValueError, IndexError):
            has_header = True
    if has_header:
        header = rows[0]
        rows = rows[1:]

    donor_idx = _resolve_cols(header, donor_spec)
    acc_idx = _resolve_cols(header, acceptor_spec)[0]
    shift = 1 if coord_base == 0 else 0

    out, bad = [], 0
    for r in rows:
        try:
            donors = [int(r[i]) + shift for i in donor_idx]
            acceptor = int(r[acc_idx]) + shift
        except (ValueError, IndexError):
            bad += 1
            continue
        out.append((donors, acceptor))
    if bad:
        sys.stderr.write("WARNING: skipped %d malformed TSV row(s)\n" % bad)
    if not out:
        sys.exit("ERROR: no usable insertion rows parsed.")
    return out, header


# =============================================================================
# geometry
# =============================================================================
class Ring:
    def __init__(self, genome_len, gap_deg=2.0):
        self.L = genome_len
        self.gap = gap_deg

    def ang(self, p):
        """genomic coord (1..L) -> angle (radians); top start, clockwise."""
        frac = (p - 1) / max(self.L - 1, 1)
        deg = 90.0 - self.gap / 2 - frac * (360.0 - self.gap)
        return np.deg2rad(deg)

    def pt(self, p, r):
        t = self.ang(p)
        return r * np.cos(t), r * np.sin(t)


def gene_lookup(genes):
    """Return f(pos)-> (name, color). Last-match wins for overlaps."""
    spans = [(g["start"], g["end"], g["name"], g["_color"]) for g in genes]

    def f(p):
        hit = None
        for s, e, name, col in spans:
            if s <= p <= e:
                hit = (name, col)
        return hit if hit else ("intergenic", "#cfcfcf")
    return f


def draw_chord(ax, ring, p1, p2, r, color, lw, alpha):
    x1, y1 = ring.pt(p1, r)
    x2, y2 = ring.pt(p2, r)
    verts = [(x1, y1), (0.0, 0.0), (x2, y2)]   # quadratic bezier through center
    codes = [Path.MOVETO, Path.CURVE3, Path.CURVE3]
    ax.add_patch(PathPatch(Path(verts, codes), fill=False, lw=lw,
                           edgecolor=color, alpha=alpha,
                           joinstyle="round", capstyle="round"))


# =============================================================================
# main
# =============================================================================
def main():
    ap = argparse.ArgumentParser(
        description="Circos chord plot of chimeric insertion donors -> acceptor.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("bed", help="BED file of gene/ORF annotations")
    ap.add_argument("fasta", help="genome FASTA (length defines the ring)")
    ap.add_argument("tsv", help="insertions TSV (donor col(s) + acceptor col)")
    ap.add_argument("-o", "--output", default="circos_chimera.png",
                    help="output image (.png/.pdf/.svg by extension)")
    ap.add_argument("--donor-cols", default="0,1",
                    help="donor column names or 0-based indices, comma-separated")
    ap.add_argument("--acceptor-col", default="2",
                    help="acceptor column name or 0-based index")
    ap.add_argument("--coord-base", type=int, choices=(0, 1), default=1,
                    help="coordinate base of TSV positions")
    ap.add_argument("--has-header", dest="has_header", action="store_true",
                    default=None, help="force: TSV has a header row")
    ap.add_argument("--no-header", dest="has_header", action="store_false",
                    help="force: TSV has no header row")
    ap.add_argument("--chrom", default=None,
                    help="chromosome to use (default: BED's chrom / first FASTA)")
    ap.add_argument("--color-by", choices=("donor", "acceptor"), default="donor",
                    help="color chords by donor or acceptor region")
    ap.add_argument("--aggregate", action="store_true",
                    help="collapse to one ribbon per gene-pair, width ~ count")
    ap.add_argument("--use-bed-colors", action="store_true",
                    help="use itemRgb from BED column 9 when present")
    ap.add_argument("--alpha", type=float, default=0.18, help="chord alpha")
    ap.add_argument("--linewidth", type=float, default=0.6, help="chord line width")
    ap.add_argument("--gap-deg", type=float, default=2.0, help="ring gap at top")
    ap.add_argument("--min-label-deg", type=float, default=3.0,
                    help="hide gene labels for arcs smaller than this (degrees)")
    ap.add_argument("--figsize", type=float, default=7.5, help="figure size (in)")
    ap.add_argument("--dpi", type=int, default=200)
    ap.add_argument("--title", default="Chimeric insertions")
    args = ap.parse_args()

    # ---- load ----
    fasta_len = parse_fasta_lengths(args.fasta)
    genes_all = parse_bed(args.bed)

    chrom = args.chrom or genes_all[0]["chrom"]
    if chrom not in fasta_len:
        # fall back to the single / first FASTA record, but warn
        first = next(iter(fasta_len))
        sys.stderr.write("WARNING: chrom %r not in FASTA (%s); using %r\n"
                         % (chrom, list(fasta_len), first))
        chrom = first
    L = fasta_len[chrom]

    genes = [g for g in genes_all if g["chrom"] == chrom]
    if not genes:
        sys.stderr.write("WARNING: no BED features on %r; ring will be unlabeled\n"
                         % chrom)
    # assign colors
    for i, g in enumerate(genes):
        g["_color"] = (g["rgb"] if (args.use_bed_colors and g["rgb"])
                       else PALETTE[i % len(PALETTE)])

    insertions, header = read_insertions(
        args.tsv, args.donor_cols, args.acceptor_col,
        args.coord_base, args.has_header)

    look = gene_lookup(genes)

    # ---- validate coordinates ----
    oob = 0
    clean = []
    for donors, acc in insertions:
        coords = donors + [acc]
        if any(c < 1 or c > L for c in coords):
            oob += 1
            continue
        clean.append((donors, acc))
    if oob:
        sys.stderr.write("WARNING: %d insertion(s) had coords outside 1..%d "
                         "and were skipped\n" % (oob, L))
    insertions = clean

    # ---- figure / ring ----
    ring = Ring(L, gap_deg=args.gap_deg)
    fig, ax = plt.subplots(figsize=(args.figsize, args.figsize))
    ax.set_aspect("equal")
    ax.axis("off")
    R_OUT, R_IN, R_CHORD = 1.0, 0.92, 0.9

    # base genome ring (covers intergenic regions)
    ax.add_patch(Wedge((0, 0), R_OUT,
                       np.rad2deg(ring.ang(L)), np.rad2deg(ring.ang(1)),
                       width=R_OUT - R_IN, facecolor="#ececec",
                       edgecolor="none", zorder=1))
    # gene wedges + labels
    for g in genes:
        th1 = np.rad2deg(ring.ang(g["end"]))
        th2 = np.rad2deg(ring.ang(g["start"]))
        ax.add_patch(Wedge((0, 0), R_OUT, th1, th2, width=R_OUT - R_IN,
                           facecolor=g["_color"], edgecolor="white", lw=0.8,
                           zorder=2))
        span_deg = abs(th2 - th1)
        if span_deg >= args.min_label_deg:
            mid = (g["start"] + g["end"]) / 2
            lx, ly = ring.pt(mid, R_OUT + 0.06)
            deg = np.rad2deg(ring.ang(mid)) % 360
            rot = deg
            ha = "left"
            if 90 < deg < 270:
                rot = deg + 180
                ha = "right"
            ax.text(lx, ly, g["name"], rotation=rot, rotation_mode="anchor",
                    ha=ha, va="center", fontsize=8, fontweight="bold",
                    color=g["_color"])

    # ---- chords ----
    pair_counts = defaultdict(int)        # (donor_gene, acc_gene) -> n
    n_chords = 0
    if args.aggregate:
        # accumulate by gene pair, then draw one chord per pair (width ~ count)
        pair_endpoints = {}               # pair -> (donor_mid, acc_mid, color)
        for donors, acc in insertions:
            ag, _ = look(acc)
            for d in donors:
                dg, dcol = look(d)
                acol = look(acc)[1]
                key = (dg, ag)
                pair_counts[key] += 1
                color = dcol if args.color_by == "donor" else acol
                # use the running mean position so the ribbon sits on the cluster
                if key not in pair_endpoints:
                    pair_endpoints[key] = [d, acc, color, 1]
                else:
                    ep = pair_endpoints[key]
                    ep[0] += d; ep[1] += acc; ep[3] += 1
        maxc = max(pair_counts.values())
        for key, ep in pair_endpoints.items():
            dmid, amid, color, n = ep[0] / ep[3], ep[1] / ep[3], ep[2], ep[3]
            lw = .06 + 5.0 * (n / maxc)
            draw_chord(ax, ring, dmid, amid, R_CHORD, color, lw,
                       min(0.85, 0.25 + 0.6 * n / maxc))
            n_chords += 1
    else:
        for donors, acc in insertions:
            ag, acol = look(acc)
            for d in donors:
                dg, dcol = look(d)
                pair_counts[(dg, ag)] += 1
                color = dcol if args.color_by == "donor" else acol
                draw_chord(ax, ring, d, acc, R_CHORD + - 0.1, color,
                           args.linewidth, args.alpha)
                n_chords += 1

    # breakpoint ticks just inside the ring (donor blue, acceptor red)
    for donors, acc in insertions:
        for d in donors:
            x1, y1 = ring.pt(d, R_IN - .01)
            x2, y2 = ring.pt(d, R_IN - 0.08)
            ax.plot([x1, x2], [y1, y2], color=C_DONOR, lw=3, alpha=1, zorder=3)
        x1, y1 = ring.pt(acc, R_IN - .01)
        x2, y2 = ring.pt(acc, R_IN - 0.08)
        ax.plot([x1, x2], [y1, y2], color=C_ACCEPT, lw=3, alpha=1, zorder=3)

    ax.set_xlim(-1.45, 1.45)
    ax.set_ylim(-1.4, 1.45)
    ax.set_title("%s  (n = %d insertions, %d chords)"
                 % (args.title, len(insertions), n_chords), fontsize=12, pad=6)
    leg = [Patch(color=C_DONOR, label="donor (5') breakpoints"),
           Patch(color=C_ACCEPT, label="acceptor / destination")]
    ax.legend(handles=leg, frameon=False, fontsize=8, ncol=2,
              loc="lower center", bbox_to_anchor=(0.5, -0.02))
    ax.text(0, -1.27,
            "chord color = %s region;  %s"
            % (args.color_by,
               "ribbon width ~ #chimeras" if args.aggregate
               else "each line = one donor->acceptor"),
            ha="center", fontsize=7.5, color="#666")

    fig.savefig(args.output, dpi=args.dpi, bbox_inches="tight")
    plt.close(fig)

    # ---- summary to stderr (guards against silent mis-mapping) ----
    sys.stderr.write("\n=== summary ===\n")
    sys.stderr.write("chrom=%s  length=%d  genes=%d\n" % (chrom, L, len(genes)))
    sys.stderr.write("insertions plotted=%d  chords=%d\n"
                     % (len(insertions), n_chords))
    sys.stderr.write("top donor->acceptor gene pairs:\n")
    for (dg, ag), c in sorted(pair_counts.items(), key=lambda kv: -kv[1])[:10]:
        sys.stderr.write("  %-12s -> %-12s  %d\n" % (dg, ag, c))
    sys.stderr.write("wrote %s\n" % args.output)


if __name__ == "__main__":
    main()

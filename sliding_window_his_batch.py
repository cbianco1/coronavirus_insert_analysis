#!/usr/bin/env python3
"""
genomic_coordinate_histogram.py
---------------------------------
Plot a sliding-window density of genomic coordinates across a 30 kb genome.

For each position p in [0, genome_size - window_size], the plotted value is the
number of input coordinates that fall within [p, p + window_size).

Windows slide 1 bp at a time by default (--step controls sampling resolution).
For a 30 kb genome this is fast; for larger genomes increase --step.

Input file format
  One integer coordinate per line.
  Lines beginning with '#' and blank lines are ignored.
  Tab-separated files are accepted; the coordinate must be the first column.

Usage examples
  # Single file
  python sliding_window_his.py coords.txt -w 250

  # All .txt files in a folder
  python sliding_window_his.py my_folder/ -w 250

  # Single file, save PNG + TSV
  python sliding_window_his.py coords.txt -w 500 -o plot.png --tsv

  # Folder run, TSV only (no PNGs)
  python sliding_window_his.py my_folder/ -w 1000 --tsv --no-plot

  # Combined TSV (one column per file) for easy Prism import
  python sliding_window_his.py my_folder/ -w 250 --tsv --combined-tsv combined.tsv
"""

import argparse
import sys
import os
import glob
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker

BAR_COLOR  = "#000000"
FILL_ALPHA = 0.0
LINE_COLOR = "#000000"


# ── argument parsing ──────────────────────────────────────────────────────────

def parse_args():
    p = argparse.ArgumentParser(
        description="Sliding-window density plot of genomic coordinates. "
                    "Accepts a single .txt file OR a folder of .txt files."
    )
    p.add_argument("input",
                   help="Input .txt file OR a folder containing .txt files")
    p.add_argument("-w", "--window", type=int, default=250,
                   help="Window size in bp  [default: 250]")
    p.add_argument("-s", "--step", type=int, default=1,
                   help="Step size in bp  [default: 1]")
    p.add_argument("-g", "--genome-size", type=int, default=30000,
                   help="Genome length in bp  [default: 30000]")
    p.add_argument("-o", "--output", default=None,
                   help="Output PNG path for single-file mode "
                        "(default: <input_stem>.png). "
                        "Ignored in folder mode (each file gets its own PNG).")
    p.add_argument("--outdir", default=None,
                   help="Directory to write all outputs when processing a folder. "
                        "Defaults to the input folder itself.")
    p.add_argument("--title", default=None,
                   help="Custom plot title (auto-generated if omitted)")
    p.add_argument("--dpi", type=int, default=150,
                   help="Output resolution in DPI  [default: 150]")
    p.add_argument("--no-stats", action="store_true",
                   help="Suppress the in-figure stats box")
    p.add_argument("--tsv", action="store_true",
                   help="Write a per-file TSV alongside each PNG "
                        "(columns: position, count)")
    p.add_argument("--no-plot", action="store_true",
                   help="Skip PNG generation (useful when you only want TSVs)")
    p.add_argument("--combined-tsv", default=None, metavar="PATH",
                   help="Also write a single combined TSV with one column per "
                        "input file (Prism-friendly). Only used in folder mode.")
    return p.parse_args()


# ── I/O helpers ───────────────────────────────────────────────────────────────

def load_coordinates(filepath):
    coords = []
    with open(filepath) as fh:
        for lineno, raw in enumerate(fh, 1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            token = line.split("\t")[0]
            try:
                coords.append(int(token))
            except ValueError:
                print(f"  Warning: line {lineno}: cannot parse {token!r} – skipped",
                      file=sys.stderr)
    return np.array(coords, dtype=int)


def collect_txt_files(folder):
    pattern = os.path.join(folder, "*.txt")
    files = sorted(glob.glob(pattern))
    if not files:
        sys.exit(f"Error: no .txt files found in {folder!r}")
    return files


def stem(filepath):
    return os.path.splitext(os.path.basename(filepath))[0]


# ── core computation ──────────────────────────────────────────────────────────

def sliding_window(coords, genome_size, window, step):
    """Return (x, y, density_full, x_all) arrays."""
    presence = np.zeros(genome_size + 1, dtype=np.int32)
    for c in coords:
        presence[c] += 1

    kernel   = np.ones(window, dtype=np.int32)
    density  = np.convolve(presence, kernel, mode="valid")
    x_all    = np.arange(len(density)) + window / 2.0

    x = x_all[::step]
    y = density[::step]
    return x, y, density, x_all


# ── TSV writers ───────────────────────────────────────────────────────────────

def write_per_file_tsv(tsv_path, x, y, label=None):
    """
    Two-column TSV: genomic_position <TAB> count
    Suitable for import into Prism as a single XY dataset.
    """
    header_x = "genomic_position_bp"
    header_y = label if label else "count"
    with open(tsv_path, "w") as fh:
        fh.write(f"{header_x}\t{header_y}\n")
        for xi, yi in zip(x, y):
            fh.write(f"{xi:.1f}\t{yi}\n")
    print(f"  Saved TSV: {tsv_path}")


def write_combined_tsv(combined_path, results):
    """
    Multi-column TSV for Prism grouped XY import.

    Layout (Prism 'Multiple X columns' or separate X per dataset):
        pos_file1  count_file1  pos_file2  count_file2  ...

    All datasets share the same x-grid (same window/step/genome-size),
    so the position columns are identical – but keeping them makes it
    trivial to paste each pair straight into a Prism XY table.
    """
    # Build header
    header_parts = []
    for label, _x, _y in results:
        header_parts.append(f"position_{label}")
        header_parts.append(f"count_{label}")
    header = "\t".join(header_parts)

    # All x vectors must be the same length (same genome / window / step)
    n_rows = len(results[0][1])

    with open(combined_path, "w") as fh:
        fh.write(header + "\n")
        for row in range(n_rows):
            parts = []
            for _label, x, y in results:
                parts.append(f"{x[row]:.1f}")
                parts.append(str(y[row]))
            fh.write("\t".join(parts) + "\n")
    print(f"Saved combined TSV: {combined_path}")


# ── plotting ──────────────────────────────────────────────────────────────────

def make_plot(x, y, density, x_all, args, n, title_override=None, png_path=None):
    fig, ax = plt.subplots(figsize=(13, 4))

    ax.fill_between(x, y, alpha=FILL_ALPHA, color=BAR_COLOR)
    ax.plot(x, y, color=LINE_COLOR, linewidth=1.0)

    ax.set_xlabel("Genomic Position (bp)", fontsize=12)
    ax.set_ylabel(f"Coordinates per {args.window:,} bp window", fontsize=12)

    title = title_override or args.title or (
        f"Sliding-Window Coordinate Density  |  "
        f"window = {args.window:,} bp  |  n = {n:,}"
    )
    ax.set_title(title, fontsize=12, pad=8)

    ax.set_xlim(0, args.genome_size)
    ax.set_ylim(bottom=0)
    ax.xaxis.set_major_formatter(ticker.FuncFormatter(lambda v, _: f"{int(v):,}"))
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=10)

    plt.tight_layout()
    out = png_path or args.output or "sliding_window_density.png"
    fig.savefig(out, dpi=args.dpi, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved PNG: {out}")


# ── per-file processing ───────────────────────────────────────────────────────

def process_file(filepath, args, outdir=None):
    """
    Process a single .txt file.
    Returns (label, x, y) for optional combined TSV assembly, or None on error.
    """
    name = stem(filepath)
    base_dir = outdir or os.path.dirname(filepath) or "."

    print(f"\n── {name} ──────────────────────────────")
    coords = load_coordinates(filepath)

    if len(coords) == 0:
        print(f"  Warning: no valid coordinates – skipping.", file=sys.stderr)
        return None

    mask      = (coords >= 0) & (coords <= args.genome_size)
    n_dropped = int((~mask).sum())
    if n_dropped:
        print(f"  Warning: {n_dropped} coordinate(s) outside "
              f"[0, {args.genome_size}] excluded.", file=sys.stderr)
    coords = coords[mask]
    n = len(coords)
    print(f"  {n:,} coordinates  |  window = {args.window:,} bp  |  "
          f"step = {args.step} bp  |  genome = {args.genome_size:,} bp")

    x, y, density, x_all = sliding_window(coords, args.genome_size,
                                           args.window, args.step)

    # ── PNG ───────────────────────────────────────────────────────────────────
    if not args.no_plot:
        png_path = os.path.join(base_dir, f"{name}.png")
        title_override = (
            None if args.title else
            f"{name}  |  window = {args.window:,} bp  |  n = {n:,}"
        )
        make_plot(x, y, density, x_all, args, n,
                  title_override=title_override, png_path=png_path)

    # ── per-file TSV ──────────────────────────────────────────────────────────
    if args.tsv:
        tsv_path = os.path.join(base_dir, f"{name}_sliding_window.tsv")
        write_per_file_tsv(tsv_path, x, y, label=name)

    # ── peak summary ──────────────────────────────────────────────────────────
    peak_idx   = int(np.argmax(density))
    peak_count = int(density[peak_idx])
    peak_pos   = int(x_all[peak_idx])
    print(f"  Peak: {peak_count} coordinates in window centred at {peak_pos:,} bp")

    return (name, x, y)


# ── main ──────────────────────────────────────────────────────────────────────

def main():
    args = parse_args()
    inp  = args.input

    # ── folder mode ───────────────────────────────────────────────────────────
    if os.path.isdir(inp):
        files  = collect_txt_files(inp)
        outdir = args.outdir or inp
        os.makedirs(outdir, exist_ok=True)
        print(f"Folder mode: {len(files)} file(s) found in {inp!r}")
        print(f"Output directory: {outdir!r}")

        results = []
        for fp in files:
            result = process_file(fp, args, outdir=outdir)
            if result is not None:
                results.append(result)

        if args.combined_tsv and results:
            write_combined_tsv(args.combined_tsv, results)

        print(f"\nDone. Processed {len(results)}/{len(files)} file(s).")

    # ── single-file mode ──────────────────────────────────────────────────────
    elif os.path.isfile(inp):
        outdir = args.outdir or os.path.dirname(inp) or "."
        os.makedirs(outdir, exist_ok=True)

        # Resolve output PNG path
        if args.output:
            png_path = args.output
        else:
            png_path = os.path.join(outdir, f"{stem(inp)}.png")
        args.output = png_path  # pass through to make_plot

        result = process_file(inp, args, outdir=outdir)

        if args.combined_tsv and result:
            write_combined_tsv(args.combined_tsv, [result])

    else:
        sys.exit(f"Error: {inp!r} is not a file or directory.")


if __name__ == "__main__":
    main()

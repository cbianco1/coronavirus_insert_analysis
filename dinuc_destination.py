#!/usr/bin/env python3
"""
dinuc_destination.py
====================
Analyze the dinucleotide formed by the two genomic nucleotides that flank each
insertion site (the "destination" site):

    genome[ref_coord_before_insertion - 1] + genome[ref_coord_before_insertion]

ref_coord_before_insertion is the 0-based coordinate written by getins.py:
after the last matched reference base, so genome[coord-1] is the last base
before the gap and genome[coord] is the first base after it.

Statistical testing mirrors dinuc_origins.py:
  - Two-tailed Monte Carlo permutation test against a genomic null
  - BH FDR correction (q < 0.05) and Bonferroni (p < 0.05/16)
  - Bootstrap 95% CIs on fold-change

Optional filters (applied before analysis):
  --min-length   : minimum insert_length (default: 1, i.e. no filter)
  --distance     : keep only rows where distance == VALUE (e.g. 1)
                   omit to keep all rows regardless of distance

Usage:
  python dinuc_destination.py genome.fasta inserts.tsv [options]
"""

import argparse
import csv
import traceback
from collections import Counter
from typing import Dict, List, Tuple

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


# ---------------------------------------------------------------------------
# FASTA loader
# ---------------------------------------------------------------------------

def load_fasta_single(path: str) -> str:
    seq = []
    with open(path) as fh:
        for line in fh:
            if not line.startswith('>'):
                seq.append(line.strip().upper())
    return ''.join(seq)


# ---------------------------------------------------------------------------
# TSV loader
# ---------------------------------------------------------------------------

def load_destinations(path: str,
                      min_length: int = 1,
                      distance_filter: int = None,
                      min_distance: int = None):
    """
    Return (coords, full_rows, header) where:
      coords    — list of 0-based ref_coord_before_insertion values
      full_rows — list of raw column lists (same order as coords)
      header    — column names from the input header line
    Skips rows where insert_length or distance (if filtering) are non-numeric.
    """
    coords    = []
    full_rows = []
    header    = []
    skipped   = 0
    with open(path) as fh:
        for line in fh:
            cols = line.rstrip('\n').split('\t')
            if cols[0] == 'read_id':
                header     = cols
                idx_coord  = header.index('ref_coord_before_insertion')
                idx_len    = header.index('insert_length')
                idx_dist   = header.index('distance') if 'distance' in header else None
                continue

            coord_str = cols[idx_coord].strip()
            len_str   = cols[idx_len].strip()

            if not coord_str.isdigit() or not len_str.isdigit():
                skipped += 1
                continue
            if int(len_str) < min_length:
                skipped += 1
                continue

            if distance_filter is not None or min_distance is not None:
                if idx_dist is None:
                    skipped += 1
                    continue
                dist_str = cols[idx_dist].strip()
                if not dist_str.isdigit():
                    skipped += 1
                    continue
                dist = int(dist_str)
                if distance_filter is not None and dist != distance_filter:
                    skipped += 1
                    continue
                if min_distance is not None and dist < min_distance:
                    skipped += 1
                    continue

            coords.append(int(coord_str))
            full_rows.append(cols)

    print(f"  Destination sites loaded : {len(coords):,}")
    print(f"  Rows skipped             : {skipped:,}")
    return coords, full_rows, header


# ---------------------------------------------------------------------------
# Per-row output
# ---------------------------------------------------------------------------

def write_per_row(path: str, header: List[str], full_rows: List[List[str]],
                  coords: List[int], genome: str):
    """Write input rows annotated with the detected destination dinucleotide."""
    glen = len(genome)
    with open(path, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t')
        w.writerow(header + ['dest_dinucleotide'])
        for cols, coord in zip(full_rows, coords):
            if coord >= 1 and coord < glen:
                dinuc = genome[coord - 1] + genome[coord]
            else:
                dinuc = 'NA'
            w.writerow(cols + [dinuc])
    print(f"Per-row TSV written: {path}")


# ---------------------------------------------------------------------------
# Permutation test
# ---------------------------------------------------------------------------

ALL_DINUCS = [a + b for a in 'ACGT' for b in 'ACGT']


class DestinationDinucTest:
    """
    Monte Carlo permutation test for destination-site dinucleotide enrichment.

    Observed: genome[coord-1] + genome[coord] for each insertion site.
    Null    : random consecutive genomic dinucleotides sampled len(coords) times.
    """

    def __init__(self, genome: str, coords: List[int],
                 n_permutations: int = 10000,
                 n_bootstrap: int = 500,
                 seed: int = None):
        self.genome        = genome
        self.coords        = coords
        self.n_permutations = n_permutations
        self.n_bootstrap   = n_bootstrap
        self.glen          = len(genome)
        if seed is not None:
            np.random.seed(seed)

    # ------------------------------------------------------------------

    def _extract_observed(self) -> List[str]:
        dinucs = []
        for coord in self.coords:
            if coord < 1 or coord >= self.glen:
                continue
            dinucs.append(self.genome[coord - 1] + self.genome[coord])
        return dinucs

    def _permuted_dinucs(self, n: int) -> List[str]:
        """Sample n random consecutive genomic dinucleotides."""
        positions = np.random.randint(1, self.glen, size=n)
        return [self.genome[p - 1] + self.genome[p] for p in positions]

    @staticmethod
    def _freqs(dinucs: List[str]) -> Dict[str, float]:
        counts = Counter(dinucs)
        total  = len(dinucs)
        return {d: counts.get(d, 0) / total if total else 0 for d in ALL_DINUCS}

    @staticmethod
    def _bh_correction(p_values: List[float]) -> List[float]:
        n          = len(p_values)
        sorted_idx = np.argsort(p_values)
        sorted_p   = np.array(p_values)[sorted_idx]
        q          = np.minimum(1.0, sorted_p / (np.arange(1, n + 1) / n))
        q          = np.minimum.accumulate(q[::-1])[::-1]
        out        = np.empty_like(q)
        out[sorted_idx] = q
        return out.tolist()

    def _bootstrap_ci(self, obs: List[str],
                      null_means: Dict[str, float]) -> Dict[str, Tuple[float, float, float]]:
        """Bootstrap CI and SEM on fold-change for each dinucleotide.

        Returns {dinuc: (ci_lower, ci_upper, sem)} where sem is the standard
        deviation of the bootstrap fold-change distribution (the standard
        bootstrap estimate of the standard error), not a normal-theory
        approximation derived from the CI bounds.
        """
        n   = len(obs)
        fcs = {d: [] for d in ALL_DINUCS}
        for _ in range(self.n_bootstrap):
            sample = [obs[i] for i in np.random.choice(n, n, replace=True)]
            freqs  = self._freqs(sample)
            for d in ALL_DINUCS:
                nm = null_means[d]
                fcs[d].append(freqs[d] / nm if nm > 0 else 0)
        return {d: (float(np.percentile(fcs[d], 2.5)),
                    float(np.percentile(fcs[d], 97.5)),
                    float(np.std(fcs[d], ddof=1)))
                for d in ALL_DINUCS}

    # ------------------------------------------------------------------

    def run(self) -> Dict:
        print(f"\n{'='*90}")
        print(f"Destination-site Dinucleotide Permutation Test")
        print(f"  genome[coord-1] + genome[coord]  (coord = ref_coord_before_insertion)")
        print(f"{'='*90}")
        print(f"Genome length   : {self.glen:,} bp")
        print(f"Insertion sites : {len(self.coords):,}")
        print(f"Permutations    : {self.n_permutations:,}")

        obs_dinucs = self._extract_observed()
        obs_freqs  = self._freqs(obs_dinucs)
        n_obs      = len(obs_dinucs)
        print(f"Dinucleotides extracted: {n_obs:,}")

        print(f"Running permutations...", end=" ", flush=True)
        null_dists = {d: [] for d in ALL_DINUCS}
        for i in range(self.n_permutations):
            if (i + 1) % max(1000, self.n_permutations // 10) == 0:
                print(f"{i+1}...", end=" ", flush=True)
            for d, f in self._freqs(self._permuted_dinucs(n_obs)).items():
                null_dists[d].append(f)
        print("Done!")

        null_means = {d: float(np.mean(null_dists[d])) for d in ALL_DINUCS}
        null_stds  = {d: float(np.std(null_dists[d]))  for d in ALL_DINUCS}

        print("Calculating bootstrap CIs...")
        cis = self._bootstrap_ci(obs_dinucs, null_means)

        p_values = []
        for d in ALL_DINUCS:
            obs  = obs_freqs[d]
            nd   = np.array(null_dists[d])
            nm   = null_means[d]
            p    = float(np.mean(np.abs(nd - nm) >= abs(obs - nm)))
            p_values.append(max(p, 1.0 / self.n_permutations))

        q_bh      = self._bh_correction(p_values)
        bonf_thr  = 0.05 / len(ALL_DINUCS)
        counts    = Counter(obs_dinucs)

        results = {
            'all_dinucleotides'         : {},
            'significant_over'          : [],
            'significant_under'         : [],
            'significant_over_stringent': [],
            'significant_under_stringent': [],
            'total_observed'            : n_obs,
        }

        for d, p, q in zip(ALL_DINUCS, p_values, q_bh):
            obs = obs_freqs[d]
            nm  = null_means[d]
            fc  = obs / nm if nm > 0 else 0
            direction    = 'Over' if obs >= nm else 'Under'
            sig_fdr      = q < 0.05
            sig_stringent = p < bonf_thr

            results['all_dinucleotides'][d] = {
                'dinucleotide'          : d,
                'observed_freq'         : obs,
                'observed_count'        : counts.get(d, 0),
                'null_mean'             : nm,
                'null_std'              : null_stds[d],
                'fold_change'           : fc,
                'fold_change_ci_lower'  : cis[d][0],
                'fold_change_ci_upper'  : cis[d][1],
                'fold_change_sem'       : cis[d][2],
                'p_value'               : p,
                'q_value_bh'            : q,
                'significant_fdr'       : sig_fdr,
                'significant_stringent' : sig_stringent,
                'direction'             : direction,
                'null_distribution'     : null_dists[d],
            }
            if sig_fdr:
                (results['significant_over'] if direction == 'Over'
                 else results['significant_under']).append(d)
            if sig_stringent:
                (results['significant_over_stringent'] if direction == 'Over'
                 else results['significant_under_stringent']).append(d)

        self._print_table(results, bonf_thr)
        return results

    @staticmethod
    def _print_table(results: Dict, bonf_thr: float):
        ad = results['all_dinucleotides']
        print(f"\n{'='*150}")
        print(f"RESULTS: destination-site flanking dinucleotide")
        print(f"{'='*150}")
        print(f"{'Dinuc':<8} {'Obs Freq':<10} {'Count':<8} {'Fold-Change':<14} "
              f"{'95% CI':<22} {'SEM':<10} {'P-value':<10} {'Q-value (BH)':<14} {'FDR*':<6} {'Stringent**'}")
        print('-' * 150)
        for d in sorted(ad):
            e   = ad[d]
            ci  = f"[{e['fold_change_ci_lower']:.3f}-{e['fold_change_ci_upper']:.3f}]"
            print(f"{d:<8} {e['observed_freq']:<10.4f} {e['observed_count']:<8} "
                  f"{e['fold_change']:<14.3f} {ci:<22} {e['fold_change_sem']:<10.4f} {e['p_value']:<10.4f} "
                  f"{e['q_value_bh']:<14.4f} "
                  f"{'***' if e['significant_fdr'] else '':<6} "
                  f"{'***' if e['significant_stringent'] else ''}")
        print('-' * 150)
        print(f"* BH FDR q < 0.05")
        print(f"** Bonferroni p < {bonf_thr:.4f}\n")


# ---------------------------------------------------------------------------
# CSV export
# ---------------------------------------------------------------------------

def export_csv(results: Dict, path: str):
    with open(path, 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['Dinucleotide', 'Observed_Frequency', 'Observed_Count',
                    'Null_Mean', 'Null_Std', 'Fold_Change',
                    'Fold_Change_CI_Lower', 'Fold_Change_CI_Upper', 'Fold_Change_SEM',
                    'P_Value', 'Q_Value_BH', 'FDR_Significant_BH',
                    'Bonferroni_Significant', 'Direction'])
        for d in sorted(results['all_dinucleotides']):
            e = results['all_dinucleotides'][d]
            w.writerow([d,
                        f"{e['observed_freq']:.6f}", e['observed_count'],
                        f"{e['null_mean']:.6f}", f"{e['null_std']:.6f}",
                        f"{e['fold_change']:.6f}",
                        f"{e['fold_change_ci_lower']:.6f}",
                        f"{e['fold_change_ci_upper']:.6f}",
                        f"{e['fold_change_sem']:.6f}",
                        f"{e['p_value']:.6f}", f"{e['q_value_bh']:.6f}",
                        str(e['significant_fdr']),
                        str(e['significant_stringent']),
                        e['direction']])
    print(f"CSV exported: {path}")


# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------

def plot_results(results: Dict, path: str):
    ad       = results['all_dinucleotides']
    dinucs   = sorted(ad.keys())
    sig_over = sorted(results['significant_over'])

    null_cols = 4
    n_sig  = len(sig_over)
    n_rows = 2 + (n_sig + null_cols - 1) // null_cols if n_sig else 2

    fig = plt.figure(figsize=(16, 3 + 3.5 * (n_rows - 1)))
    gs  = fig.add_gridspec(n_rows, 4, hspace=0.35, wspace=0.3)

    fc_arr    = np.array([ad[d]['fold_change'] for d in dinucs])
    p_arr     = np.array([ad[d]['p_value']     for d in dinucs])
    q_arr     = np.array([ad[d]['q_value_bh']  for d in dinucs])
    neg_log_p = -np.log10(p_arr + 1e-300)
    colors_v  = ['red' if q < 0.05 else 'gray' for q in q_arr]

    # Panel A: Volcano
    ax_a = fig.add_subplot(gs[0, :])
    ax_a.scatter(np.log2(fc_arr + 1e-10), neg_log_p,
                 c=colors_v, s=150, alpha=0.6, edgecolors='black')
    ax_a.axvline(0, color='black', linestyle='--', alpha=0.5)
    ax_a.axhline(-np.log10(0.05), color='red', linestyle='--',
                 alpha=0.5, label='Nominal p=0.05')
    ax_a.set_xlabel('log2(Fold-change)', fontsize=11, fontweight='bold')
    ax_a.set_ylabel('-log10(P-value)',   fontsize=11, fontweight='bold')
    ax_a.set_title('A. Volcano Plot: Destination-site Dinucleotide Enrichment',
                   fontsize=12, fontweight='bold', loc='left')
    ax_a.legend()
    ax_a.grid(alpha=0.3)
    for i, d in enumerate(dinucs):
        if q_arr[i] < 0.05:
            ax_a.annotate(d, (np.log2(fc_arr[i] + 1e-10), neg_log_p[i]),
                          fontsize=9, fontweight='bold')

    # Panel B: Fold-change bar
    ax_b      = fig.add_subplot(gs[1, 0:2])
    sorted_d  = sorted(dinucs, key=lambda d: ad[d]['fold_change'], reverse=True)
    fc_vals   = [ad[d]['fold_change']          for d in sorted_d]
    ci_lo     = [ad[d]['fold_change_ci_lower']  for d in sorted_d]
    ci_hi     = [ad[d]['fold_change_ci_upper']  for d in sorted_d]
    colors_b  = ['red' if ad[d]['significant_fdr'] else 'lightgray' for d in sorted_d]
    y_pos     = np.arange(len(sorted_d))
    errors    = [np.array(fc_vals) - np.array(ci_lo),
                 np.array(ci_hi)   - np.array(fc_vals)]
    ax_b.barh(y_pos, fc_vals, xerr=errors, capsize=5,
              color=colors_b, edgecolor='black', alpha=0.7)
    ax_b.axvline(1, color='black', linestyle='--', linewidth=2,
                 label='Expected (no bias)')
    ax_b.set_yticks(y_pos)
    ax_b.set_yticklabels(sorted_d)
    ax_b.set_xlabel('Fold-change (95% CI)', fontsize=11, fontweight='bold')
    ax_b.set_title('B. Fold-Change with Bootstrap CI',
                   fontsize=12, fontweight='bold', loc='left')
    ax_b.legend()
    ax_b.grid(alpha=0.3, axis='x')

    # Panel C: -log10 Q-values
    ax_c       = fig.add_subplot(gs[1, 2])
    neg_log_q  = -np.log10(q_arr + 1e-300)
    sidx       = np.argsort(neg_log_q)[::-1]
    sorted_q_d = [dinucs[i] for i in sidx]
    sorted_nlq = neg_log_q[sidx]
    colors_c   = ['red' if v > -np.log10(0.05) else 'lightgray' for v in sorted_nlq]
    ax_c.barh(range(len(sorted_nlq)), sorted_nlq,
              color=colors_c, edgecolor='black', alpha=0.7)
    ax_c.axvline(-np.log10(0.05), color='red', linestyle='--',
                 linewidth=2, label='FDR threshold (q=0.05)')
    ax_c.set_yticks(range(len(sorted_q_d)))
    ax_c.set_yticklabels(sorted_q_d, fontsize=9)
    ax_c.set_xlabel('-log10(Q-value)', fontsize=11, fontweight='bold')
    ax_c.set_title('C. FDR-Adjusted Significance',
                   fontsize=12, fontweight='bold', loc='left')
    ax_c.legend(fontsize=9)
    ax_c.grid(alpha=0.3, axis='x')

    # Panels D+: Null distributions for overrepresented significant dinucleotides
    for idx, d in enumerate(sig_over):
        row = 2 + idx // null_cols
        col = idx % null_cols
        ax  = fig.add_subplot(gs[row, col])
        nd  = ad[d]['null_distribution']
        obs_f = ad[d]['observed_freq']
        ax.hist(nd, bins=40, alpha=0.6, color='steelblue',
                edgecolor='black', label='Null')
        ax.axvline(obs_f, color='red', linestyle='--', linewidth=2.5,
                   label=f'Observed ({obs_f:.4f})')
        ax.axvline(float(np.mean(nd)), color='green', linestyle=':',
                   linewidth=2, label=f'Null mean ({np.mean(nd):.4f})')
        ax.set_xlabel('Frequency', fontsize=10)
        ax.set_ylabel('Count',     fontsize=10)
        ax.set_title(f"{d}  {ad[d]['fold_change']:.2f}x  (q={ad[d]['q_value_bh']:.4f})",
                     fontsize=11, fontweight='bold', loc='left')
        ax.legend(fontsize=8)
        ax.grid(alpha=0.3)

    plt.suptitle(
        f"Destination-site flanking dinucleotide  —  "
        f"{len(sig_over)} overrepresented  |  n={results['total_observed']:,} sites",
        fontsize=13, fontweight='bold', y=0.998)
    plt.savefig(path, dpi=300, bbox_inches='tight')
    print(f"Figure saved: {path}")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description='Dinucleotide enrichment at insertion destination sites '
                    '(genome[coord-1] + genome[coord]).')
    parser.add_argument('genome',  help='Reference genome FASTA (single sequence)')
    parser.add_argument('tsv',     help='TSV with ref_coord_before_insertion column (from getins.py)')
    parser.add_argument('-n', '--permutations', type=int, default=10000)
    parser.add_argument('-b', '--bootstrap',    type=int, default=500)
    parser.add_argument('-s', '--seed',         type=int, default=None)
    parser.add_argument('--min-length',         type=int, default=1,
                        help='Minimum insert_length to include (default: 1)')
    parser.add_argument('--distance',     type=int, default=None,
                        help='Keep only rows where distance == VALUE')
    parser.add_argument('--min-distance', type=int, default=None,
                        help='Keep only rows where distance >= VALUE (e.g. 2 for distance > 1)')
    parser.add_argument('--out-csv',    default='destination_dinuc_results.csv')
    parser.add_argument('--out-figure', default='destination_dinuc_results.png')
    parser.add_argument('--out-rows',   default=None,
                        help='Per-row TSV: input columns + dest_dinucleotide (optional)')
    args = parser.parse_args()

    print(f"Loading genome  : {args.genome}")
    genome = load_fasta_single(args.genome)
    print(f"  Genome length : {len(genome):,} bp")

    print(f"Loading TSV     : {args.tsv}")
    if args.distance is not None:
        dist_label = f"distance={args.distance}"
    elif args.min_distance is not None:
        dist_label = f"distance>={args.min_distance}"
    else:
        dist_label = "all distances"
    print(f"  Filters       : insert_length >= {args.min_length}, {dist_label}")
    coords, full_rows, header = load_destinations(args.tsv,
                                                  min_length=args.min_length,
                                                  distance_filter=args.distance,
                                                  min_distance=args.min_distance)
    if not coords:
        print("No coordinates loaded — check filters or file format.")
        return

    if args.out_rows:
        write_per_row(args.out_rows, header, full_rows, coords, genome)

    test    = DestinationDinucTest(genome, coords,
                                   n_permutations=args.permutations,
                                   n_bootstrap=args.bootstrap,
                                   seed=args.seed)
    results = test.run()

    try:
        export_csv(results, args.out_csv)
    except Exception as e:
        print(f"ERROR exporting CSV: {e}")
        traceback.print_exc()

    try:
        plot_results(results, args.out_figure)
    except Exception as e:
        print(f"ERROR plotting: {e}")
        traceback.print_exc()

    print(f"\n{'='*60}")
    print(f"Done.")
    print(f"  CSV    : {args.out_csv}")
    print(f"  Figure : {args.out_figure}")
    print(f"{'='*60}\n")


if __name__ == '__main__':
    main()

#!/usr/bin/env python3
"""
Genomic Dinucleotide Junction Analysis
=======================================

Analyzes dinucleotide patterns at both ends of insert sequences mapped to a genome.
Supports fuzzy matching (up to 3 mismatches by default) on both forward and reverse strands.

Two analyses are performed:
  Analysis 1 (5' junction): [genomic nt immediately upstream of insert][first nt of insert]
  Analysis 2 (3' junction): [last nt of insert][genomic nt immediately downstream of insert]

Statistical testing:
  - Inserts are mapped via approximate string matching (default: 0-3 mismatches)
  - Inserts are searched on both forward (+) and reverse (-) strands
  - Inserts that map zero times or more than once (across all strands) are excluded
  - Two-tailed Monte Carlo permutation testing for significance
  - Two FDR thresholds: BH correction (q < 0.05) and stringent Bonferroni (p < 0.05/16)

INPUT:
  genome_fasta   : FASTA file containing the genome (single sequence)
  inserts_fasta  : FASTA file containing insert sequences (one or more)

OUTPUT:
  Two CSV files and two figures (one per junction analysis).

Usage:
  python dinuc_origins.py genome.fa inserts.fa [options]
"""

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
from collections import Counter
from typing import List, Dict, Tuple, Optional
import argparse
import csv
from scipy import stats
import traceback


# ---------------------------------------------------------------------------
# FASTA loading
# ---------------------------------------------------------------------------

def reverse_complement(seq: str) -> str:
    """Compute reverse complement of a DNA sequence."""
    complement = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G'}
    return ''.join(complement.get(n, 'N') for n in reversed(seq))


def hamming_distance(s1: str, s2: str) -> int:
    """Compute Hamming distance between two sequences of equal length."""
    return sum(c1 != c2 for c1, c2 in zip(s1, s2))


def find_approximate_matches(genome: str, pattern: str, max_mismatches: int = 3) -> List[int]:
    """
    Find all positions in genome where pattern matches with up to max_mismatches.
    Returns list of 0-based starting positions.
    """
    matches = []
    plen = len(pattern)
    for i in range(len(genome) - plen + 1):
        if hamming_distance(genome[i:i+plen], pattern) <= max_mismatches:
            matches.append(i)
    return matches

def load_fasta_single(filename: str) -> str:
    """Load the first sequence from a FASTA file."""
    sequence = []
    found = False
    with open(filename, 'r') as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                if found:
                    break  # stop after first record
                found = True
            elif found:
                sequence.append(line)
    return ''.join(sequence).upper()


def load_fasta_multi(filename: str) -> Dict[str, str]:
    """Load all sequences from a FASTA file. Returns {header: sequence}."""
    sequences = {}
    current_header = None
    current_seq = []
    with open(filename, 'r') as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                if current_header is not None:
                    sequences[current_header] = ''.join(current_seq).upper()
                current_header = line[1:]
                current_seq = []
            else:
                current_seq.append(line)
    if current_header is not None:
        sequences[current_header] = ''.join(current_seq).upper()
    return sequences


# ---------------------------------------------------------------------------
# Mapping
# ---------------------------------------------------------------------------

def find_matches_at_level(genome: str, pattern: str, target_mismatches: int) -> List[int]:
    """Find all positions where pattern matches with exactly target_mismatches mismatches."""
    matches = []
    plen = len(pattern)
    for i in range(len(genome) - plen + 1):
        if hamming_distance(genome[i:i+plen], pattern) == target_mismatches:
            matches.append(i)
    return matches


def map_inserts(genome: str, inserts: Dict[str, str], max_mismatches: int = 3) -> Dict[str, Tuple[int, str]]:
    """
    Map each insert to the genome with hierarchical fuzzy matching on both strands.
    
    For each insert, attempts to match with progressively higher mismatch tolerance:
      - First tries perfect matches (0 mismatches)
      - If no perfect matches, tries exactly 1 mismatch
      - If no 1-mismatch matches, tries exactly 2 mismatches
      - And so on up to max_mismatches
    
    Returns a dict {header: (start_position, strand)} where:
      - start_position is 0-based on the specified strand
      - strand is '+' (forward/positive) or '-' (reverse/negative)
    
    Each insert must map exactly once at its matched mismatch level.
    Inserts mapping 2+ times at any level (across all strands) are excluded.
    """
    mapped = {}
    skipped_no_match = 0
    skipped_multi = 0
    mismatch_levels = {i: 0 for i in range(max_mismatches + 1)}

    # Prepare reverse complement
    genome_rc = reverse_complement(genome)
    genome_len = len(genome)

    for header, seq in inserts.items():
        found = False
        seq_len = len(seq)
        
        # Try each mismatch level in order, from 0 to max_mismatches
        for mismatch_level in range(max_mismatches + 1):
            # Find matches on forward strand at exactly this mismatch level
            matches_forward = find_matches_at_level(genome, seq, mismatch_level)
            
            # Find matches on reverse strand at exactly this mismatch level
            # When searching reverse-complemented genome, search for the UNMODIFIED insert sequence
            # (because reverse-complementing the genome brings negative-strand sequences to positive strand form)
            matches_reverse_rc = find_matches_at_level(genome_rc, seq, mismatch_level)
            
            # Convert reverse-complement positions back to forward strand coordinates
            # If a match is at position X on genome_rc, it corresponds to position
            # (genome_len - X - seq_len) on the forward strand
            matches_reverse = [(genome_len - pos - seq_len, '-') for pos in matches_reverse_rc]
            
            # Combine matches from both strands at this level
            all_matches = [(pos, '+') for pos in matches_forward] + matches_reverse
            
            # Deduplicate by position (same genomic locus)
            unique_positions = {}
            for pos, strand in all_matches:
                if pos not in unique_positions:
                    unique_positions[pos] = (pos, strand)
            all_matches = list(unique_positions.values())
            
            if len(all_matches) > 0:
                # Found matches at this level
                if len(all_matches) == 1:
                    # Exactly one match - accept it and stop searching
                    pos, strand = all_matches[0]
                    mapped[header] = (pos, strand)
                    mismatch_levels[mismatch_level] += 1
                else:
                    # Multiple matches at this level - reject and stop searching
                    skipped_multi += 1
                
                found = True
                break  # Stop searching at higher mismatch levels
        
        if not found:
            skipped_no_match += 1

    print(f"  Inserts mapped uniquely (hierarchical matching, up to {max_mismatches} mismatches):")
    total_mapped = 0
    for level in range(max_mismatches + 1):
        if mismatch_levels[level] > 0:
            print(f"    - {mismatch_levels[level]:,} at {level} mismatch{'es' if level != 1 else ''}")
            total_mapped += mismatch_levels[level]
    print(f"  Total inserts mapped: {total_mapped:,}")
    print(f"  Inserts with no match (any strand)            : {skipped_no_match:,}")
    print(f"  Inserts with >1 match (on either strand)     : {skipped_multi:,}")

    return mapped


def extract_junctions(genome: str,
                      inserts: Dict[str, str],
                      mapped: Dict[str, Tuple[int, str]]) -> Tuple[List[str], List[str]]:
    """
    For each uniquely mapped insert (on either strand), extract both junction dinucleotides.

    For forward strand (+):
      Analysis 1 (5' junction): genome[start-1] + insert[0]
      Analysis 2 (3' junction): insert[-1]      + genome[start + len(insert)]

    For reverse strand (-):
      The original insert matches genome_rc directly; map_inserts stores `start`
      as a FORWARD coordinate, so convert it back to a genome_rc coordinate
      (ref_start) and read the junctions there in the minus-strand frame:
      Analysis 1 (5' junction): genome_rc[ref_start-1] + insert[0]
      Analysis 2 (3' junction): insert[-1]             + genome_rc[ref_start + len(insert)]

    This makes a plus-strand insert and its minus-strand twin at the same locus
    yield reverse-complementary junctions, as base-pairing requires.

    Returns (junctions_5prime, junctions_3prime).
    Entries where the flanking position falls outside the genome are skipped.
    """
    junctions_5 = []
    junctions_3 = []

    genome_len = len(genome)
    genome_rc = reverse_complement(genome)

    for header, (start, strand) in mapped.items():
        seq = inserts[header]
        if strand == '+':
            ref = genome
            ref_start = start
        else:  # strand == '-': insert sits on genome_rc; map back the coordinate
            ref = genome_rc
            ref_start = genome_len - start - len(seq)

        end = ref_start + len(seq)  # 0-based, exclusive

        # 5' junction
        upstream_idx = ref_start - 1
        if upstream_idx >= 0:
            dinuc_5 = ref[upstream_idx] + seq[0]
            junctions_5.append(dinuc_5)

        # 3' junction
        downstream_idx = end  # first nt after insert (on the reference strand being used)
        if downstream_idx < len(ref):
            dinuc_3 = seq[-1] + ref[downstream_idx]
            junctions_3.append(dinuc_3)

    return junctions_5, junctions_3


# ---------------------------------------------------------------------------
# Core statistical analysis
# ---------------------------------------------------------------------------

class DinucleotidePermutationTest:
    """
    Monte Carlo permutation test for dinucleotide junction enrichment.

    The null distribution is built by sampling random consecutive dinucleotides
    from the genome. This reflects the genome's background dinucleotide composition
    without any bias from the insert sequences themselves.
    """

    NUCLEOTIDES = ['A', 'T', 'G', 'C']
    ALL_DINUCS = [n1 + n2 for n1 in ['A', 'T', 'G', 'C'] for n2 in ['A', 'T', 'G', 'C']]

    def __init__(self,
                 genome: str,
                 inserts: Dict[str, str],
                 mapped: Dict[str, Tuple[int, str]],
                 junction: str,
                 n_permutations: int = 10000,
                 n_bootstrap: int = 500,
                 seed: int = None):
        """
        Args:
            genome       : Full genome string (uppercase)
            inserts      : {header: sequence} for ALL inserts
            mapped       : {header: (0-based start, strand)} for uniquely mapped inserts
            junction     : '5prime' or '3prime'
            n_permutations: Monte Carlo iterations
            n_bootstrap  : Bootstrap samples for CI
            seed         : RNG seed
        """
        self.genome = genome
        self.inserts = inserts
        self.mapped = mapped
        self.junction = junction
        self.n_permutations = n_permutations
        self.n_bootstrap = n_bootstrap
        self.genome_len = len(genome)

        if seed is not None:
            np.random.seed(seed)

        # Pre-compute insert lengths for permutation
        self.insert_lengths = [len(inserts[h]) for h in mapped]

    # ------------------------------------------------------------------
    # Observed junction extraction
    # ------------------------------------------------------------------

    def _extract_observed(self) -> List[str]:
        """Extract observed junction dinucleotides from both forward and reverse strand matches.

        Minus-strand inserts: map_inserts stores `start` as a forward coordinate,
        so convert back to a genome_rc coordinate (ref_start) and read the junction
        on genome_rc using the original insert. (See extract_junctions.)
        """
        dinucs = []
        genome_rc = reverse_complement(self.genome)
        genome_len = len(self.genome)

        for header, (start, strand) in self.mapped.items():
            seq = self.inserts[header]
            if strand == '+':
                ref = self.genome
                ref_start = start
            else:  # strand == '-'
                ref = genome_rc
                ref_start = genome_len - start - len(seq)

            end = ref_start + len(seq)
            if self.junction == '5prime':
                idx = ref_start - 1
                if idx >= 0:
                    dinucs.append(ref[idx] + seq[0])
            else:  # 3prime
                idx = end
                if idx < len(ref):
                    dinucs.append(seq[-1] + ref[idx])
        return dinucs

    # ------------------------------------------------------------------
    # Permutation: shuffle insert start positions randomly
    # ------------------------------------------------------------------

    def _permuted_dinucs(self) -> List[str]:
        """
        Draw one permuted sample (pure genomic null).

        Both nucleotides of the dinucleotide are sampled from the genome,
        removing any influence of insert sequence composition from the null.

        For each insert, pick a random valid position and read two consecutive
        genomic nucleotides straddling the equivalent junction boundary:

          5' junction: genome[rand_start - 1] + genome[rand_start]
          3' junction: genome[rand_end  - 1] + genome[rand_end]

        This makes the 5' and 3' null distributions directly comparable, as
        both reflect only the background dinucleotide composition of the genome.
        """
        dinucs = []
        for insert_len in self.insert_lengths:
            # For both junctions we need two consecutive genomic positions,
            # so valid range is 1..(genome_len - 1) — the dinucleotide
            # genome[i-1]+genome[i] is valid for i in [1, genome_len-1].
            # We additionally ensure the notional insert fits within the genome.
            if self.junction == '5prime':
                # rand_start >= 1  (so genome[rand_start-1] exists)
                # rand_start + insert_len <= genome_len  (insert fits)
                lo = 1
                hi = self.genome_len - insert_len
            else:
                # rand_end = rand_start + insert_len
                # rand_end >= 1          (so genome[rand_end-1] exists)
                # rand_end <= genome_len - 1  (so genome[rand_end] exists)
                lo = 0
                hi = self.genome_len - insert_len - 1

            if hi < lo:
                continue  # insert too long for this genome (shouldn't happen)

            rand_start = np.random.randint(lo, hi + 1)
            rand_end   = rand_start + insert_len

            if self.junction == '5prime':
                dinucs.append(self.genome[rand_start - 1] + self.genome[rand_start])
            else:
                dinucs.append(self.genome[rand_end - 1] + self.genome[rand_end])

        return dinucs

    # ------------------------------------------------------------------
    # Frequency helpers
    # ------------------------------------------------------------------

    @staticmethod
    def _freqs(dinucs: List[str]) -> Dict[str, float]:
        counts = Counter(dinucs)
        total = len(dinucs)
        return {d: counts.get(d, 0) / total if total > 0 else 0
                for d in DinucleotidePermutationTest.ALL_DINUCS}

    # ------------------------------------------------------------------
    # Bootstrap CI
    # ------------------------------------------------------------------

    def _bootstrap_ci(self, obs_dinucs: List[str], null_means: Dict[str, float]) -> Dict[str, Tuple[float, float, float]]:
        """Bootstrap CI and SEM on fold-change for each dinucleotide.

        Returns {dinuc: (ci_lower, ci_upper, sem)} where sem is the standard
        deviation of the bootstrap fold-change distribution (the standard
        bootstrap estimate of the standard error), not a normal-theory
        approximation derived from the CI bounds.
        """
        n = len(obs_dinucs)
        bootstrap_fcs = {d: [] for d in self.ALL_DINUCS}

        for _ in range(self.n_bootstrap):
            sample = [obs_dinucs[i] for i in np.random.choice(n, n, replace=True)]
            freqs = self._freqs(sample)
            for d in self.ALL_DINUCS:
                nm = null_means[d]
                bootstrap_fcs[d].append(freqs[d] / nm if nm > 0 else 0)

        cis = {}
        for d in self.ALL_DINUCS:
            arr = np.array(bootstrap_fcs[d])
            cis[d] = (float(np.percentile(arr, 2.5)), float(np.percentile(arr, 97.5)), float(np.std(arr, ddof=1)))
        return cis

    # ------------------------------------------------------------------
    # BH FDR correction
    # ------------------------------------------------------------------

    @staticmethod
    def _bh_correction(p_values: List[float]) -> List[float]:
        n = len(p_values)
        sorted_idx = np.argsort(p_values)
        sorted_p = np.array(p_values)[sorted_idx]

        q_values = np.minimum(1.0, sorted_p / (np.arange(1, n + 1) / n))
        q_values = np.minimum.accumulate(q_values[::-1])[::-1]

        unsorted_q = np.empty_like(q_values)
        unsorted_q[sorted_idx] = q_values
        return unsorted_q.tolist()

    # ------------------------------------------------------------------
    # Main run
    # ------------------------------------------------------------------

    def run(self) -> Dict:
        label = "5' junction [upstream genomic nt][first insert nt]" \
            if self.junction == '5prime' \
            else "3' junction [last insert nt][downstream genomic nt]"

        print(f"\n{'='*90}")
        print(f"Monte Carlo Permutation Test: {label}")
        print(f"{'='*90}")
        print(f"Genome length        : {self.genome_len:,} bp")
        print(f"Inserts analyzed     : {len(self.mapped):,}")
        print(f"Permutations         : {self.n_permutations:,}")
        print(f"Bootstrap samples    : {self.n_bootstrap:,}")

        obs_dinucs = self._extract_observed()
        obs_freqs = self._freqs(obs_dinucs)

        print(f"Junction dinucleotides extracted: {len(obs_dinucs):,}")
        print(f"\nRunning permutations...", end=" ", flush=True)

        # Build null distributions
        null_dists = {d: [] for d in self.ALL_DINUCS}
        for i in range(self.n_permutations):
            if (i + 1) % max(1000, self.n_permutations // 10) == 0:
                print(f"{i+1}...", end=" ", flush=True)
            perm_freqs = self._freqs(self._permuted_dinucs())
            for d in self.ALL_DINUCS:
                null_dists[d].append(perm_freqs[d])

        print("Done!")

        null_means = {d: float(np.mean(null_dists[d])) for d in self.ALL_DINUCS}
        null_stds  = {d: float(np.std(null_dists[d]))  for d in self.ALL_DINUCS}

        print("Calculating bootstrap confidence intervals...")
        cis = self._bootstrap_ci(obs_dinucs, null_means)

        # P-values (two-tailed): fraction of null with |deviation| >= observed |deviation|
        p_values = []
        for d in self.ALL_DINUCS:
            obs = obs_freqs[d]
            nd  = np.array(null_dists[d])
            null_mean = null_means[d]
            obs_dev = np.abs(obs - null_mean)
            null_devs = np.abs(nd - null_mean)
            p_val = float(np.mean(null_devs >= obs_dev))
            p_values.append(max(p_val, 1.0 / self.n_permutations))  # floor at 1/n_perms

        # Two FDR corrections: standard BH (q < 0.05) and stringent Bonferroni (p < 0.05/16)
        q_values_bh = self._bh_correction(p_values)
        bonferroni_threshold = 0.05 / len(self.ALL_DINUCS)

        # Assemble results
        results = {'junction': self.junction, 'label': label,
                   'all_dinucleotides': {}, 'significant_over': [], 'significant_under': [],
                   'significant_over_stringent': [], 'significant_under_stringent': [],
                   'total_observed': len(obs_dinucs)}

        counts = Counter(obs_dinucs)
        for d, p, q_bh in zip(self.ALL_DINUCS, p_values, q_values_bh):
            obs  = obs_freqs[d]
            nm   = null_means[d]
            fc   = obs / nm if nm > 0 else 0
            direction = 'Over' if obs >= nm else 'Under'
            sig_bh = q_bh < 0.05
            sig_stringent = p < bonferroni_threshold

            results['all_dinucleotides'][d] = {
                'dinucleotide'        : d,
                'observed_freq'       : obs,
                'observed_count'      : counts.get(d, 0),
                'null_mean'           : nm,
                'null_std'            : null_stds[d],
                'fold_change'         : fc,
                'fold_change_ci_lower': cis[d][0],
                'fold_change_ci_upper': cis[d][1],
                'fold_change_sem'     : cis[d][2],
                'p_value'             : p,
                'q_value_bh'          : q_bh,
                'significant_fdr'     : sig_bh,
                'significant_stringent': sig_stringent,
                'direction'           : direction,
                'null_distribution'   : null_dists[d],
            }
            if sig_bh:
                (results['significant_over'] if direction == 'Over'
                 else results['significant_under']).append(d)
            if sig_stringent:
                (results['significant_over_stringent'] if direction == 'Over'
                 else results['significant_under_stringent']).append(d)

        self._print_table(results)
        return results

    # ------------------------------------------------------------------
    # Console table
    # ------------------------------------------------------------------

    @staticmethod
    def _print_table(results: Dict):
        print(f"\n{'='*150}")
        print(f"RESULTS: {results['label']}")
        print(f"{'='*150}")
        print(f"{'Dinuc':<8} {'Obs Freq':<10} {'Count':<8} {'Fold-Change':<14} "
              f"{'95% CI':<20} {'SEM':<10} {'P-value':<10} {'Q-value (BH)':<12} {'FDR*':<5} {'Stringent**':<10}")
        print(f"{'-'*150}")
        for d in sorted(results['all_dinucleotides']):
            e = results['all_dinucleotides'][d]
            sig_fdr = "***" if e['significant_fdr'] else ""
            sig_stringent = "***" if e['significant_stringent'] else ""
            ci  = f"[{e['fold_change_ci_lower']:.3f}-{e['fold_change_ci_upper']:.3f}]"
            print(f"{d:<8} {e['observed_freq']:<10.4f} {e['observed_count']:<8} "
                  f"{e['fold_change']:<14.3f} {ci:<20} {e['fold_change_sem']:<10.4f} {e['p_value']:<10.4f} "
                  f"{e['q_value_bh']:<12.4f} {sig_fdr:<5} {sig_stringent:<10}")
        print(f"{'-'*150}")
        print(f"* BH FDR q-value < 0.05 (standard)")
        print(f"** Bonferroni-corrected p-value < {0.05/16:.4f} (stringent)\n")


# ---------------------------------------------------------------------------
# CSV export
# ---------------------------------------------------------------------------

def export_csv(results: Dict, filename: str):
    with open(filename, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['Junction', 'Dinucleotide', 'Observed_Frequency', 'Observed_Count',
                    'Null_Mean', 'Null_Std', 'Fold_Change',
                    'Fold_Change_CI_Lower', 'Fold_Change_CI_Upper', 'Fold_Change_SEM',
                    'P_Value', 'Q_Value_BH', 'FDR_Significant_BH', 'Bonferroni_Significant',
                    'Direction'])
        for d in sorted(results['all_dinucleotides']):
            e = results['all_dinucleotides'][d]
            w.writerow([
                results['junction'], d,
                f"{e['observed_freq']:.6f}", e['observed_count'],
                f"{e['null_mean']:.6f}", f"{e['null_std']:.6f}",
                f"{e['fold_change']:.6f}",
                f"{e['fold_change_ci_lower']:.6f}",
                f"{e['fold_change_ci_upper']:.6f}",
                f"{e['fold_change_sem']:.6f}",
                f"{e['p_value']:.6f}",
                f"{e['q_value_bh']:.6f}",
                str(e['significant_fdr']),
                str(e['significant_stringent']),
                e['direction']
            ])
    print(f"CSV exported: {filename}")


# ---------------------------------------------------------------------------
# Plotting
# ---------------------------------------------------------------------------

def plot_results(results: Dict, filename: str):
    """
    Create comprehensive multi-panel figure summarizing results.
    
    Panel A: Volcano plot (fold-change vs. -log10(p-value), colored by FDR significance)
    Panel B: Sorted bar plot of fold-changes with 95% CIs
    Panel C: -log10(q-values) sorted
    Panels D+: Null distributions for overrepresented dinucleotides
    """
    ad = results['all_dinucleotides']
    dinucs = sorted(ad.keys())
    sig_over = sorted(results['significant_over'])

    # Figure layout: 3 rows top (A, B+C), plus one row per sig dinuc (up to 4 per row)
    null_cols = 4
    n_sig = len(sig_over)
    n_rows = 2 + (n_sig + null_cols - 1) // null_cols if n_sig else 2

    fig = plt.figure(figsize=(16, 3 + 3.5 * (n_rows - 1)))
    gs = fig.add_gridspec(n_rows, 4, hspace=0.35, wspace=0.3)

    # ---- Panel A: Volcano ----
    fc_arr    = np.array([ad[d]['fold_change'] for d in dinucs])
    p_arr     = np.array([ad[d]['p_value']     for d in dinucs])
    q_arr     = np.array([ad[d]['q_value_bh']     for d in dinucs])
    neg_log_p = -np.log10(p_arr + 1e-300)
    colors_v  = ['red' if q < 0.05 else 'gray' for q in q_arr]

    # ---- Panel A: Volcano ----
    ax_a = fig.add_subplot(gs[0, :])
    ax_a.scatter(np.log2(fc_arr + 1e-10), neg_log_p,
                 c=colors_v, s=150, alpha=0.6, edgecolors='black')
    ax_a.axvline(0, color='black', linestyle='--', alpha=0.5)
    ax_a.axhline(-np.log10(0.05), color='red', linestyle='--',
                 alpha=0.5, label='Nominal p=0.05')
    ax_a.set_xlabel('log2(Fold-change)', fontsize=11, fontweight='bold')
    ax_a.set_ylabel('-log10(P-value)',   fontsize=11, fontweight='bold')
    ax_a.set_title('A. Volcano Plot: Dinucleotide Enrichment/Depletion',
                   fontsize=12, fontweight='bold', loc='left')
    ax_a.legend()
    ax_a.grid(alpha=0.3)
    for i, d in enumerate(dinucs):
        if q_arr[i] < 0.05:
            ax_a.annotate(d, (np.log2(fc_arr[i] + 1e-10), neg_log_p[i]),
                          fontsize=9, fontweight='bold')

    # ---- Panel B: Fold-change bar (sorted) ----
    ax_b = fig.add_subplot(gs[1, 0:2])
    sorted_d  = sorted(dinucs, key=lambda d: ad[d]['fold_change'], reverse=True)
    fc_vals   = [ad[d]['fold_change']         for d in sorted_d]
    ci_lo     = [ad[d]['fold_change_ci_lower'] for d in sorted_d]
    ci_hi     = [ad[d]['fold_change_ci_upper'] for d in sorted_d]
    colors_b  = ['red' if ad[d]['significant_fdr'] else 'lightgray' for d in sorted_d]
    y_pos     = np.arange(len(sorted_d))
    errors    = [np.array(fc_vals) - np.array(ci_lo),
                 np.array(ci_hi)  - np.array(fc_vals)]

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

    # ---- Panel C: -log10 Q-values ----
    ax_c = fig.add_subplot(gs[1, 2])
    neg_log_q    = -np.log10(q_arr + 1e-300)
    sidx         = np.argsort(neg_log_q)[::-1]
    sorted_q_d   = [dinucs[i] for i in sidx]
    sorted_nlq   = neg_log_q[sidx]
    colors_c     = ['red' if v > -np.log10(0.05) else 'lightgray'
                    for v in sorted_nlq]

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

    # ---- Panels D+: Null distributions for overrepresented dinucleotides ----
    if sig_over:
        for idx, d in enumerate(sig_over):
            row = 2 + (idx // null_cols)
            col = idx % null_cols
            ax  = fig.add_subplot(gs[row, col])

            nd      = ad[d]['null_distribution']
            obs_f   = ad[d]['observed_freq']
            fc      = ad[d]['fold_change']
            qv      = ad[d]['q_value_bh']

            ax.hist(nd, bins=40, alpha=0.6, color='steelblue',
                    edgecolor='black', label='Null distribution')
            ax.axvline(obs_f, color='red', linestyle='--', linewidth=2.5,
                       label=f'Observed ({obs_f:.4f})')
            ax.axvline(np.mean(nd), color='green', linestyle=':',
                       linewidth=2, label=f'Null mean ({np.mean(nd):.4f})')
            ax.set_xlabel('Dinucleotide frequency', fontsize=10)
            ax.set_ylabel('Count', fontsize=10)
            ax.set_title(f"{d}  {fc:.2f}x enriched  (q={qv:.4f})",
                         fontsize=11, fontweight='bold', loc='left')
            ax.legend(fontsize=8)
            ax.grid(alpha=0.3)

    junction_label = ("5' junction: [upstream genomic nt][first insert nt]"
                      if results['junction'] == '5prime'
                      else "3' junction: [last insert nt][downstream genomic nt]")
    n_sig = len(sig_over)
    plt.suptitle(f"{junction_label}  —  {n_sig} overrepresented dinucleotide(s)",
                 fontsize=13, fontweight='bold', y=0.998)

    plt.savefig(filename, dpi=300, bbox_inches='tight')
    print(f"Figure saved: {filename}")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description='Dinucleotide junction analysis at both ends of mapped insert sequences (forward and reverse strand, fuzzy matching)'
    )
    parser.add_argument('genome',  help='FASTA file with genome sequence (single sequence)')
    parser.add_argument('inserts', help='FASTA file with insert sequences')
    parser.add_argument('-n', '--permutations', type=int, default=10000,
                        help='Number of Monte Carlo permutations (default: 10000)')
    parser.add_argument('-b', '--bootstrap', type=int, default=500,
                        help='Bootstrap samples for CI (default: 500)')
    parser.add_argument('-m', '--mismatches', type=int, default=3,
                        help='Maximum number of mismatches for fuzzy matching (default: 3)')
    parser.add_argument('--out-5prime-csv',    default='results_5prime.csv',
                        help='CSV output for 5\' junction (default: results_5prime.csv)')
    parser.add_argument('--out-3prime-csv',    default='results_3prime.csv',
                        help='CSV output for 3\' junction (default: results_3prime.csv)')
    parser.add_argument('--out-5prime-figure', default='results_5prime.png',
                        help='Figure output for 5\' junction (default: results_5prime.png)')
    parser.add_argument('--out-3prime-figure', default='results_3prime.png',
                        help='Figure output for 3\' junction (default: results_3prime.png)')
    parser.add_argument('-s', '--seed', type=int, default=None,
                        help='Random seed for reproducibility')

    args = parser.parse_args()

    # ---- Load data ----
    print(f"Loading genome from  : {args.genome}")
    genome = load_fasta_single(args.genome)
    print(f"  Genome length      : {len(genome):,} bp")

    print(f"Loading inserts from : {args.inserts}")
    inserts = load_fasta_multi(args.inserts)
    print(f"  Inserts loaded     : {len(inserts):,}")

    if not genome or not inserts:
        print("Error: failed to load genome or inserts.")
        return

    # ---- Map inserts ----
    print(f"\nMapping inserts to genome (hierarchical matching: 0→1→...→{args.mismatches} mismatches, both strands, unique only)...")
    mapped = map_inserts(genome, inserts, max_mismatches=args.mismatches)

    if not mapped:
        print("Error: no inserts mapped uniquely. Exiting.")
        return

    # ---- Analysis 1: 5' junction ----
    try:
        print("\n" + "="*90)
        print("ANALYSIS 1: 5' JUNCTION")
        print("="*90)
        test5 = DinucleotidePermutationTest(
            genome, inserts, mapped,
            junction='5prime',
            n_permutations=args.permutations,
            n_bootstrap=args.bootstrap,
            seed=args.seed,
        )
        results5 = test5.run()
        
        try:
            export_csv(results5, args.out_5prime_csv)
        except Exception as e:
            print(f"ERROR exporting 5' CSV: {e}")
            traceback.print_exc()
        
        try:
            plot_results(results5, args.out_5prime_figure)
        except Exception as e:
            print(f"ERROR plotting 5' results: {e}")
            traceback.print_exc()
    
    except Exception as e:
        print(f"ERROR in 5' junction analysis: {e}")
        traceback.print_exc()

    # ---- Analysis 2: 3' junction ----
    try:
        print("\n" + "="*90)
        print("ANALYSIS 2: 3' JUNCTION")
        print("="*90)
        test3 = DinucleotidePermutationTest(
            genome, inserts, mapped,
            junction='3prime',
            n_permutations=args.permutations,
            n_bootstrap=args.bootstrap,
            seed=args.seed,
        )
        results3 = test3.run()
        
        try:
            export_csv(results3, args.out_3prime_csv)
        except Exception as e:
            print(f"ERROR exporting 3' CSV: {e}")
            traceback.print_exc()
        
        try:
            plot_results(results3, args.out_3prime_figure)
        except Exception as e:
            print(f"ERROR plotting 3' results: {e}")
            traceback.print_exc()
    
    except Exception as e:
        print(f"ERROR in 3' junction analysis: {e}")
        traceback.print_exc()

    print(f"\n{'='*90}")
    print("Analysis complete.")
    print(f"  5' junction CSV    : {args.out_5prime_csv}")
    print(f"  5' junction figure : {args.out_5prime_figure}")
    print(f"  3' junction CSV    : {args.out_3prime_csv}")
    print(f"  3' junction figure : {args.out_3prime_figure}")
    print(f"{'='*90}\n")


if __name__ == '__main__':
    main()

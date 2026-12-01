# Junction homology and U-N at ambiguous insertion junctions (HCoV-OC43 WT, SARS-CoV-2 WT)

Two questions about inserted sequences found in sequencing reads:
1. How much homology (microhomology) is there between an insert and the genome flank at its junction, compared with the same inserts placed at random genome positions?
2. Do ambiguous inserts have a U upstream of the origin (5' junction) or as the last insert base (3' junction) more often than random placement (a "UN" dinucleotide across the junction)?

## Requirements
Python 3 (tested with 3.12). The analysis uses only the standard library; `make_supp_table.py` also needs `openpyxl` (`pip install -r requirements.txt`).

## Run
From anywhere (paths are relative to this folder):
```
bash scripts/run_all.sh
```
This is the same as `bash scripts/run_dataset.sh OC43`, `bash scripts/run_dataset.sh SC2`, then `python3 scripts/make_supp_table.py`.
Intermediate files are written to `intermediate/` (git-ignored) and results to `results/`.
Expected results are included in `results/`; a fresh run reproduces them exactly.

## Steps
| Step | Script | Reads | Writes |
|---|---|---|---|
| 1 | `prepare_sets.py DS` | `input/DS_amb.txt`, genome | `intermediate/DS/` filter_log.txt, insert_set.tsv, ambiguous.tsv, unambiguous.tsv, unambiguous.fasta |
| 2 | `build_candidates.py DS` | ambiguous.tsv, genome | `intermediate/DS/` amb_cand.fasta, candidate_table.tsv (every equivalent junction placement that maps exactly once) |
| 3 | `microhomology.py DS` | insert_set.tsv, genome | `intermediate/DS/insert_table.tsv`, `results/DS/microhomology_summary.txt` (real vs 20 random genome-wide placements per insert) |
| 4 | `anyU.py DS` | candidate files, genome | `results/DS/anyU_summary.txt` (U at the cut vs the same candidate windows at random positions) |
| 5 | `make_supp_table.py` | `results/*/*.txt` | `results/supplementary_table.tsv` and `.xlsx` (legend: `results/supplementary_table_legend.txt`) |

`DS` is `OC43` or `SC2`. `common.py` holds the paths and filters and is imported by the others.

## Inputs
- `input/OC43_amb.txt`, `input/SC2_amb.txt`: one row per insert, produced by our `ambiguous_sites.py` (not included; it needs the read alignments). Columns include the insert sequence, the reference coordinate before the insertion, the distance to the origin, right/left shift and `is_ambiguous`. Read IDs were replaced by sequential labels.
- `input/reference/`: HCoV-OC43 construct (30,747 nt) and SARS-CoV-2 NC_045512.2 (29,903 nt).

## Filters
Insert >= 11 nt; single origin; >= 1 bp between insertion site and origin (not a tandem copy); length-scaled mismatch rule for the origin match (0 mismatches for 11-12 nt, 1 for 13-15, 2 for 16-17, 3 for >= 18). Result: OC43 10,800 inserts (5,834 ambiguous), SARS-CoV-2 3,769 (2,053 ambiguous).

## Notes
- Only the genome-wide random null is computed. Random draws use fixed seeds (OC43 3, SC2 4) and depend on the row order of the input files.
- Inserts with no exactly mapping candidate placement are excluded from the U-at-the-cut analysis.

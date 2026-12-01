# Human-genome mapping and feature extraction (SARS-CoV-2 / HCoV-OC43 inserts, native vs dinucleotide-shuffled)

Only the programs used to (1) make the shuffled controls, (2) map inserts to GRCh38 and annotate the matches, and
(3) extract host-match features and compare native with shuffled inserts. The viral-genome matching, the figure
scripts and the Prism export are not included. All paths are relative to this folder, so it can be moved.

## Layout
- `scripts/` the programs below, `run_analysis.sh` (steps 3-6) and `dinuc_map.slurm` (steps 1-2, cluster).
- `input/sequences/` shuffled FASTAs (the sequences that were mapped) and key tables pairing each shuffle with its native insert.
- `intermediate/` per-read summaries written by the scripts (`ext_*.jsonl`, `sam_*.json`).
- `output/` `host_metrics_native_vs_dinuc.json` (all host metrics), `genome_class_share.tsv`.
- Not copied (16 GB): the bowtie2 SAMs and annotated TSVs. Point `DATA` at a folder that has
  `human_mapping/{SC2,OC43}/{native,dinuc1,dinuc2,dinuc3}/` (in this project: `../FINAL_native_vs_dinuc/input`).
- Not copied: the GRCh38 reference (`GCA_000001405.15_GRCh38_no_alt_analysis_set` + bowtie2 index, RefSeq GFF `...full_analysis_set.refseq_annotation.gff.gz`, and `GRCh38_no_alt.fa.gz` for `genome_class_share.py`).

## Programs, in the order they were used
| Step | Program | Input -> output |
|---|---|---|
| 0 | `prep_inserts.py` | provides `dinuc_shuffle()` (Altschul-Erickson shuffle: keeps length, dinucleotide counts, first and last base). Imported by `make_shuffles.py`; not run on its own. |
| 1 | `make_shuffles.py` | `intermediate/ext_{sc2,OC43}_inserts_11_to_34.jsonl` -> 3 shuffles per insert (`intermediate/shuffles_regenerated/`: key tables + FASTAs), with a check of length, dinucleotide counts and end bases. Fixed seeds; the output is identical to `input/sequences/`. |
| 2 | `dinuc_map.slurm` | shuffle FASTAs -> bowtie2 (`--end-to-end -L 11 -N 0 -i C,1,0 --score-min C,0,0 --ignore-quals --n-ceil L,0,0 -k 100000 --mm`, GRCh38 no_alt) -> `annotate_bowtie2_hits.py` |
| 2 | `annotate_bowtie2_hits.py` | SAM + RefSeq GFF (+ reads FASTA) -> `*_annotated.tsv` (one row per read, locus, annotation; transcript level; exon / exon_boundary / intron; biotype; unmapped reads added with 0 loci) |
| 3 | `extract.py` | annotated TSV -> `intermediate/ext_*.jsonl` (per read: loci, + / - strand, chromosome counts, best-ranking class 1-6, sense / antisense). Class rules are in `cls()`. |
| 4 | `sam_metrics.py` | shuffle SAM -> `intermediate/sam_*_dinuc{k}.json` (loci, strand, chromosome per read) |
| 4 | `native_sam_counts.py` | native SAM -> alignment counts per read, unmapped list (completeness check) |
| 5 | `dinuc_analysis.py` | `ext_*`, `sam_*`, key tables -> `output/host_metrics_native_vs_dinuc.json`: match rate by length, median loci 11-16 nt, strand, chromosome shares (r vs genome), class composition, sense fraction; paired design, bootstrap CIs |
| 6 | `genome_class_share.py N_SAMPLES seed` | samples random non-N positions of GRCh38 and classifies them with the same rules -> `output/genome_class_share.tsv` (share by base and for 15-nt windows) |

Run order: `bash scripts/run_analysis.sh` (set `DATA`). Step 6 needs `HUMAN_GENOME_DIR` (folder with `GRCh38_no_alt.fa.gz`, its `.fai`/`.gzi`, and the RefSeq GFF) and is run separately.

## Software
bowtie2 2.5.5; Python 3.12 with numpy 1.26.4, scipy 1.13.1, pandas 2.2.2, pysam 0.23.3, ncls 0.0.71 (local; the cluster environment used for the bowtie2 annotation step was not recorded).

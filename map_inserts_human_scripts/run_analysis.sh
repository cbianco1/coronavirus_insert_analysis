#!/bin/bash
# Steps 3-6 (analysis of the human mapping). Steps 1-2 (bowtie2 + annotation) are scripts/dinuc_map.slurm on the cluster.
# DATA must contain  human_mapping/{SC2,OC43}/{native,dinuc1,dinuc2,dinuc3}/  with the SAMs and *_annotated.tsv files.
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
DATA=${DATA:-$ROOT/input}
S=$ROOT/scripts; I=$ROOT/intermediate; mkdir -p "$I" "$ROOT/output"
for VP in SC2:sc2 OC43:OC43; do
  V=${VP%%:*}; p=${VP##*:}; H=$DATA/human_mapping/$V
  # per-read summaries of the native and shuffled sets
  python3 -I $S/extract.py $H/native/${p}_inserts_11_to_34_annotated.tsv $I/ext_${p}_inserts_11_to_34.jsonl
  python3 -I $S/native_sam_counts.py $H/native/${p}_inserts_11_to_34.merged.sam $I/native_sam_counts_${p}.json
  for k in 1 2 3; do
    python3 -I $S/extract.py $H/dinuc$k/${p}_dinuc${k}_annotated.tsv $I/ext_${p}_dinuc$k.jsonl
    python3 -I $S/sam_metrics.py ${p}_dinuc$k $H/dinuc$k/${p}_dinuc$k.sam $I/sam_${p}_dinuc$k.json
  done
done
# optional: regenerate the shuffles (needs ext_*_inserts_11_to_34.jsonl above); compare with input/sequences/
python3 -I $S/make_shuffles.py
# host metrics, native vs dinucleotide shuffles  -> output/host_metrics_native_vs_dinuc.json
python3 -I $S/dinuc_analysis.py
# genome share of each functional class (needs HUMAN_GENOME_DIR); N_SAMPLES as you choose:
#   HUMAN_GENOME_DIR=/path/to/human_genome python3 -I $S/genome_class_share.py N_SAMPLES 1

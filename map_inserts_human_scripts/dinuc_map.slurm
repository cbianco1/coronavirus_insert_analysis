#!/bin/bash
#SBATCH --job-name=dinuc_map
#SBATCH --array=0-5                 # six sets: sc2_dinuc1-3, OC43_dinuc1-3 (one task each)
#SBATCH --cpus-per-task=4           # matches -p 4 used for the original alignments
#SBATCH --mem=32G                   # bowtie2 index is memory-mapped (--mm); annotation step needs the rest
#SBATCH --time=06:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
##SBATCH --partition=YOUR_PARTITION # uncomment / edit for your cluster
##SBATCH --account=YOUR_ACCOUNT

# Usage (from the project directory that contains reference_genome/, seqs_to_map/ and annotate_bowtie2_hits.py):
#   mkdir -p logs && sbatch dinuc_map.slurm
# Optional: MERGE_SCRIPT=/path/to/merge_capped_into_sam.py  (see note below)
set -euo pipefail

PROJECT_DIR=${PROJECT_DIR:-$SLURM_SUBMIT_DIR}
cd "$PROJECT_DIR"

# conda environment: set CONDA_ENV to the name of your new environment, e.g.
#   sbatch --export=ALL,CONDA_ENV=my_env dinuc_map.slurm      (or edit the default below)
CONDA_ENV=${CONDA_ENV:-YOUR_ENV_NAME}
source ~/miniconda3/etc/profile.d/conda.sh     # edit if conda lives elsewhere (e.g. ~/anaconda3, or 'module load conda')
conda activate "$CONDA_ENV"

# fail fast, before spending time on the alignment, if anything is missing
bowtie2 --version | head -1 || { echo "bowtie2 not found in $CONDA_ENV"; exit 1; }
python -c "import pandas, numpy, ncls" || { echo "need: pip install pandas numpy ncls (in $CONDA_ENV)"; exit 1; }

IDX=reference_genome/GRCh38_noalt_index/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.bowtie_index
GFF=reference_genome/GCA_000001405.15_GRCh38_full_analysis_set.refseq_annotation.gff.gz

NAMES=(sc2_dinuc1 sc2_dinuc2 sc2_dinuc3 OC43_dinuc1 OC43_dinuc2 OC43_dinuc3)
N=${NAMES[$SLURM_ARRAY_TASK_ID]}
FA=seqs_to_map/$N.fasta
[ -s "$FA" ]               || { echo "missing $FA"; exit 1; }
[ -s "$IDX.1.bt2" ]        || { echo "missing bowtie2 index $IDX"; exit 1; }
[ -s annotate_bowtie2_hits.py ] || { echo "missing annotate_bowtie2_hits.py"; exit 1; }
mkdir -p "$N" logs
echo "[$(date)] $N: $(grep -c '>' $FA) sequences"

# 1) alignment - same settings as the existing SAMs (taken from their @PG line)
bowtie2 -x "$IDX" -f "$FA" \
        --end-to-end -L 11 -N 0 -i C,1,0 --score-min C,0,0 \
        --ignore-quals --n-ceil L,0,0 -k 100000 \
        -p "$SLURM_CPUS_PER_TASK" --reorder --mm \
        --met-file "$N/metrics.tsv" --met 60 \
        -S "$N/$N.sam"

# 1b) reads that hit the -k 100000 cap were re-scanned exactly for the earlier sets with merge_capped_into_sam.py
#     (not in the folder I was given). If you have it, set MERGE_SCRIPT and adapt its arguments below.
SAM="$N/$N.sam"
if [ -n "${MERGE_SCRIPT:-}" ]; then
  echo "NOTE: run $MERGE_SCRIPT here with your usual arguments; write the result to $N/$N.merged.sam and set SAM accordingly"
fi

# 2) annotation against the RefSeq GFF (adds unmapped reads from the FASTA as n_loci = 0)
python annotate_bowtie2_hits.py "$SAM" --gff "$GFF" \
        --out "$N/${N}_annotated.tsv" --fasta "$FA" --sample "$N"

echo "[$(date)] $N done: $(grep -vc '^@' $SAM) alignment lines, $(wc -l < $N/${N}_annotated.tsv) annotation rows"

#!/bin/bash
#SBATCH --job-name=split_ATAC_fragments
#SBATCH --output=split_ATAC_fragments_%j.out
#SBATCH --error=split_ATAC_fragments_%j.err
#SBATCH --partition=scavenge
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=10
#SBATCH --mem=64G

set -euo pipefail

# ============================================================
# Input and output
# ============================================================

INDIR="/gpfs/ycga/work/liu_yang/xd97/Four_Omics_analysis/2_CERE/2_ATAC/1_cellranger/ATACCERE/CellRanger/ATACCERE/outs"
FRAG="${INDIR}/fragments.tsv.gz"
OUTDIR="/gpfs/ycga/work/liu_yang/xd97/Four_Omics_analysis/2_CERE/2_ATAC/2_split"

HUMAN_FRAG="${OUTDIR}/human_fragments.tsv.gz"
MOUSE_FRAG="${OUTDIR}/mouse_fragments.tsv.gz"

mkdir -p "${OUTDIR}"

# ============================================================
# Load software
# 根据你集群上的环境选择一种

module load miniconda
conda activate atac_pipeline_env_V6
module load HTSlib

# ============================================================



command -v bgzip >/dev/null 2>&1 || {
    echo "ERROR: bgzip was not found in PATH"
    exit 1
}

command -v tabix >/dev/null 2>&1 || {
    echo "ERROR: tabix was not found in PATH"
    exit 1
}

if [[ ! -s "${FRAG}" ]]; then
    echo "ERROR: input fragments file does not exist: ${FRAG}"
    exit 1
fi

echo "Start time: $(date)"
echo "Input: ${FRAG}"
echo "Output directory: ${OUTDIR}"

# ============================================================
# Split human fragments
# Remove the hg38_ prefix from chromosome names
# ============================================================

echo "Splitting human fragments..."

gzip -dc "${FRAG}" |
awk -F'\t' '
BEGIN {
    OFS = "\t"
}
!/^#/ && $1 ~ /^hg38_/ {
    sub(/^hg38_/, "", $1)
    print
}
' |
bgzip -@ "${SLURM_CPUS_PER_TASK}" -c > "${HUMAN_FRAG}"

if [[ ! -s "${HUMAN_FRAG}" ]]; then
    echo "ERROR: human fragments file is empty"
    exit 1
fi

# ============================================================
# Split mouse fragments
# Remove the mm10_ prefix from chromosome names
# ============================================================

echo "Splitting mouse fragments..."

gzip -dc "${FRAG}" |
awk -F'\t' '
BEGIN {
    OFS = "\t"
}
!/^#/ && $1 ~ /^mm10_/ {
    sub(/^mm10_/, "", $1)
    print
}
' |
bgzip -@ "${SLURM_CPUS_PER_TASK}" -c > "${MOUSE_FRAG}"

if [[ ! -s "${MOUSE_FRAG}" ]]; then
    echo "ERROR: mouse fragments file is empty"
    exit 1
fi

# ============================================================
# Create tabix indexes
# ============================================================

echo "Creating tabix indexes..."

tabix -f -p bed "${HUMAN_FRAG}"
tabix -f -p bed "${MOUSE_FRAG}"

# ============================================================
# Basic validation
# ============================================================

echo
echo "Human chromosomes:"
tabix -l "${HUMAN_FRAG}" | head -30

echo
echo "Mouse chromosomes:"
tabix -l "${MOUSE_FRAG}" | head -30

echo
echo "Output files:"
ls -lh \
    "${HUMAN_FRAG}" \
    "${HUMAN_FRAG}.tbi" \
    "${MOUSE_FRAG}" \
    "${MOUSE_FRAG}.tbi"

echo
echo "First three human records:"
gzip -dc "${HUMAN_FRAG}" | head -3 || true

echo
echo "First three mouse records:"
gzip -dc "${MOUSE_FRAG}" | head -3 || true

echo
echo "Finished successfully: $(date)"
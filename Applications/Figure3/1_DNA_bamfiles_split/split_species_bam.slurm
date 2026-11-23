#!/bin/bash
#SBATCH --job-name=split_species_bam
#SBATCH --partition=day
#SBATCH --cpus-per-task=20
#SBATCH --mem=96G
#SBATCH --time=24:00:00
#SBATCH --output=split_species_bam_%j.out

set -euo pipefail

# ============================================================
# 1. Load environment
# ============================================================

module load miniconda
conda activate /home/xd97/.conda/envs/CNV_env

# ============================================================
# 2. Input and output directories
# ============================================================

input_dir="/gpfs/ycga/work/liu_yang/xd97/Four_Omics_analysis/2_CERE/4_ATAC_GENOME2batch_for_CNV/2_Upstream/per_spot"

output_root="/gpfs/ycga/work/liu_yang/xd97/Four_Omics_analysis/2_CERE/4_ATAC_GENOME2batch_for_CNV/3_split"

human_dir="${output_root}/human"
mouse_dir="${output_root}/mouse"

threads="${SLURM_CPUS_PER_TASK:-20}"

mkdir -p "${human_dir}"
mkdir -p "${mouse_dir}"

# ============================================================
# 3. Check required programs
# ============================================================

command -v samtools >/dev/null 2>&1 || {
    echo "ERROR: samtools was not found."
    exit 1
}

# Check whether input BAM files exist
shopt -s nullglob
bam_files=("${input_dir}"/*.bam)
shopt -u nullglob

if [[ ${#bam_files[@]} -eq 0 ]]; then
    echo "ERROR: no BAM files found in:"
    echo "${input_dir}"
    exit 1
fi

echo "Number of input BAM files: ${#bam_files[@]}"
echo "Threads: ${threads}"
echo "Human output: ${human_dir}"
echo "Mouse output: ${mouse_dir}"

# ============================================================
# 4. Process every spot
# ============================================================

for bam in "${bam_files[@]}"; do

    spot=$(basename "${bam}" .bam)

    human_bam="${human_dir}/${spot}.bam"
    mouse_bam="${mouse_dir}/${spot}.bam"

    echo "============================================================"
    echo "Processing spot: ${spot}"
    echo "Input BAM: ${bam}"
    echo "Start time: $(date)"
    echo "============================================================"

    # --------------------------------------------------------
    # Check input BAM
    # --------------------------------------------------------

    if ! samtools quickcheck -v "${bam}"; then
        echo "ERROR: input BAM failed quickcheck: ${bam}"
        exit 1
    fi

    # Create BAM index if it does not exist
    if [[ ! -f "${bam}.bai" && ! -f "${bam%.bam}.bai" && ! -f "${bam}.csi" ]]; then
        echo "BAM index was not found. Creating index..."

        samtools index -@ "${threads}" "${bam}"
    fi

    # ========================================================
    # 4.1 Extract human alignments
    # ========================================================

    human_regions=$(
        samtools idxstats "${bam}" |
        awk '
        $1 ~ /^GRCh38_chr([1-9]|1[0-9]|2[0-2]|X|Y)$/ {
            print $1
        }'
    )

    if [[ -z "${human_regions}" ]]; then
        echo "WARNING: no human primary chromosomes found for ${spot}"
    else
        echo "Extracting human alignments..."

    samtools view \
    -@ "${threads}" \
    -h \
    "${bam}" \
    ${human_regions} |
    awk 'BEGIN {
        OFS = "\t"
    }

    /^@SQ/ {
        if ($0 ~ /SN:GRCh38_chr([1-9]|1[0-9]|2[0-2]|X|Y)([[:space:]]|$)/) {
            sub(/SN:GRCh38_/, "SN:")
            print
        }
        next
    }

    /^@/ {
        print
        next
    }

    {
        sub(/^GRCh38_/, "", $3)

        if ($7 == "=" || $7 == "*") {
        } else if ($7 ~ /^GRCh38_/) {
            sub(/^GRCh38_/, "", $7)
        } else {
            $7 = "*"
            $8 = 0
            $9 = 0
        }

        print
    }' |
    samtools view \
        -@ "${threads}" \
        -b \
        - |
    samtools sort \
        -@ "${threads}" \
        -o "${human_bam}" \
        -

        samtools index -@ "${threads}" "${human_bam}"

        if ! samtools quickcheck -v "${human_bam}"; then
            echo "ERROR: human BAM failed quickcheck: ${human_bam}"
            exit 1
        fi

        human_reads=$(samtools view -@ "${threads}" -c "${human_bam}")

        echo "Human BAM completed: ${human_bam}"
        echo "Human alignments: ${human_reads}"
    fi

    # ========================================================
    # 4.2 Extract mouse alignments
    # ========================================================

    mouse_regions=$(
        samtools idxstats "${bam}" |
        awk '
        $1 ~ /^mm10___chr([1-9]|1[0-9]|X|Y)$/ {
            print $1
        }'
    )

    if [[ -z "${mouse_regions}" ]]; then
        echo "WARNING: no mouse primary chromosomes found for ${spot}"
    else
        echo "Extracting mouse alignments..."

        samtools view \
    -@ "${threads}" \
    -h \
    "${bam}" \
    ${mouse_regions} |
    awk 'BEGIN {
        OFS = "\t"
    }

    /^@SQ/ {
        if ($0 ~ /SN:mm10___chr([1-9]|1[0-9]|X|Y)([[:space:]]|$)/) {
            sub(/SN:mm10___/, "SN:")
            print
        }
        next
    }

    /^@/ {
        print
        next
    }

    {
        sub(/^mm10___/, "", $3)

        if ($7 == "=" || $7 == "*") {
        } else if ($7 ~ /^mm10___/) {
            sub(/^mm10___/, "", $7)
        } else {
            $7 = "*"
            $8 = 0
            $9 = 0
        }

        print
    }' |
    samtools view \
        -@ "${threads}" \
        -b \
        - |
    samtools sort \
        -@ "${threads}" \
        -o "${mouse_bam}" \
        -

        samtools index -@ "${threads}" "${mouse_bam}"

        if ! samtools quickcheck -v "${mouse_bam}"; then
            echo "ERROR: mouse BAM failed quickcheck: ${mouse_bam}"
            exit 1
        fi

        mouse_reads=$(samtools view -@ "${threads}" -c "${mouse_bam}")

        echo "Mouse BAM completed: ${mouse_bam}"
        echo "Mouse alignments: ${mouse_reads}"
    fi

    echo "Finished spot: ${spot}"
    echo "End time: $(date)"

done

echo "============================================================"
echo "All human and mouse BAM files completed."
echo "Human BAM directory: ${human_dir}"
echo "Mouse BAM directory: ${mouse_dir}"
echo "Completion time: $(date)"
echo "============================================================"
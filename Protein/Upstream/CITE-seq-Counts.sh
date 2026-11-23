#!/bin/bash
#SBATCH --partition=day
#SBATCH --job-name=CITE-seq-Counts
#SBATCH --mail-type=END
#SBATCH --mail-user=xiangjun.di@yale.edu
#SBATCH -o test.%j.out
#SBATCH -e test.%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=20g 
#SBATCH --time=2:00:00

set -euo pipefail
module load miniconda
conda activate dbit

# FASTQ reads
read_BC="/gpfs/ycga/work/liu_yang/xd97/Four_Omics_analysis/3_Human/1_BRT01/7_Citeseq/ADTBRT01/output/tmp/ADTBRT01_R2.fastq.gz"
read_Seq="/gpfs/ycga/work/liu_yang/xd97/Four_Omics_analysis/3_Human/1_BRT01/7_Citeseq/ADTBRT01/output/tmp/ADTBRT01_R1.fastq.gz"

# Output folder
OUTPUT="/gpfs/ycga/work/liu_yang/xd97/Four_Omics_analysis/3_Human/1_BRT01/7_Citeseq/ADTBRT01/output_final"
mkdir -p "$OUTPUT"

CITE-seq-Count \
  -R1 "$read_BC" \
  -R2 "$read_Seq" \
  -t TAG_LIST_Hu154.csv \
  -trim 21 \
  -cbf 1 -cbl 16 \
  -umif 17 -umil 26 \
  -cells 2500 \
  -wl WHITELIST_ADT_72x72.csv \
  -T 10 \
  -o "$OUTPUT"

#!/bin/bash
#SBATCH --job-name=spatialDNA_pipeline
#SBATCH --partition=day
#SBATCH --cpus-per-task=20
#SBATCH --mem=80G
#SBATCH --time=8:00:00
#SBATCH --output=scDNA_pipeline.%j.out
#SBATCH --error=scDNA_pipeline.%j.err
#SBATCH --mail-type=END
#SBATCH --mail-user=xiangjun.di@yale.edu

# ========== 修改你的环境加载部分 ==========
module load miniconda
conda activate /home/xd97/.conda/envs/CNV_env

# ========== 输入文件和参考基因组路径 ==========
R1=/vast/palmer/scratch/liu_yang/xd97/FourOmics_Demo_github/Demo_FASTQ_100K/GENOEMBY/GENOEMBY_1.fq.gz
R2=/vast/palmer/scratch/liu_yang/xd97/FourOmics_Demo_github/Demo_FASTQ_100K/GENOEMBY/GENOEMBY_2.fq.gz
REF=/vast/palmer/pi/liu_yang/dixj/@1_coprofile_2025/co/CNV_pipeline_test_0526/1_Spatial_CNV/refGenome/mm10.fa
OUTDIR=/vast/palmer/scratch/liu_yang/xd97/FourOmics_Demo_github/Demo_FASTQ_100K/GENOEMBY

THREADS=$SLURM_CPUS_PER_TASK

# ========== 运行 pipeline ==========
python spatial_DNA_pipeline.py \
  -r1 $R1 \
  -r2 $R2 \
  -ref $REF \
  -o $OUTDIR \
  -t $THREADS


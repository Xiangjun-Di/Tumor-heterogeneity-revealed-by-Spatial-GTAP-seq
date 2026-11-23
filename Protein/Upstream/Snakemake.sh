#!/bin/bash
#SBATCH --job-name=CITEseq_pipeline   
#SBATCH --output=logs/snakemake_%j.log  
#SBATCH --error=logs/snakemake_%j.err   
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20            
#SBATCH --mem=50G                     
#SBATCH --time=4:00:00                
#SBATCH --partition=day
#SBATCH --mail-type=END
#SBATCH --mail-user=xiangjun.di@yale.edu

# --------------------------------------
# 激活 conda 环境
# --------------------------------------
echo "Activating conda environment..."
module load miniconda
conda activate atac_pipeline_env_V6

# --------------------------------------
# 创建日志目录
# --------------------------------------
mkdir -p logs

# --------------------------------------
# 运行 Snakemake
# --------------------------------------
echo "Starting Snakemake workflow..."

cores=$SLURM_CPUS_PER_TASK
snakemake -j $cores --rerun-incomplete

echo "Snakemake workflow finished."











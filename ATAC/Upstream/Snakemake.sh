#!/bin/bash
#SBATCH --partition=day 
#SBATCH --job-name=ATAC
#SBATCH --ntasks=1 --cpus-per-task=10
#SBATCH --mem=80g
#SBATCH --time=12:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=xiangjun.di@yale.edu
#SBATCH -o Snakemake.%j.out
#SBATCH -e Snakemake.%j.err

module load miniconda
conda activate atac_pipeline_env_V6 

SLURM_ARGS="-p {cluster.partition} -J {cluster.job-name} -n {cluster.ntasks} -c {cluster.cpus-per-task} \
--mem={cluster.mem} -t {cluster.time} --mail-type={cluster.mail-type} --mail-user={cluster.mail-user} \
-o {cluster.output} -e {cluster.error}"

snakemake -j 20 --cluster-config cluster.json --cluster "sbatch $SLURM_ARGS"


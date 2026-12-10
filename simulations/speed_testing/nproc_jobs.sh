#!/usr/bin/bash
#SBATCH --cpus-per-task=1 # or whatever nproc you are testing
#SBATCH --mem=15g
#SBATCH --nodelist=r105u04n04

module load miniconda
conda activate UCA_4.4.1

subsampling_size=$1
nproc=$2

Rscript nproc_uca.R $subsampling_size $nproc

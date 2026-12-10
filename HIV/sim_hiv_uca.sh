#!/usr/bin/bash
#SBATCH --cpus-per-task=10
#SBATCH --mem=20g
#SBATCH --time=1-0:00:00
#SBATCH --nodes=1

module load miniconda
conda activate UCA_4.4.1

nproc=$1
resolve=$2
checkGenes=$3

Rscript sim_hiv.R $nproc $resolve $checkGenes

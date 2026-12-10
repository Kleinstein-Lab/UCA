#!/usr/bin/bash
#SBATCH --cpus-per-task=15
#SBATCH --mem=5g
#SBATCH --time=1-0:00:00
#SBATCH --nodes=1

module load miniconda
conda activate UCA_4.4.1

Rscript paired_uca.R

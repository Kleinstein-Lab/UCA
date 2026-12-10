#!/usr/bin/bash
#SBATCH --nodelist=r105u04n04
#SBATCH --cpus-per-task=10
#SBATCH --nodes=1

module load miniconda
conda activate UCA_4.4.1

nproc_test=$1

Rscript run_uca.R $nproc_test

#!/bin/bash
#SBATCH --job-name=linearham
#SBATCH --mem=5G
#SBATCH --cpus-per-task=1
#SBATCH -t 7-0:00:00
#SBATCH --partition=pi_kleinstein
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=cole.jensen@yale.edu

APPTAINER_IMAGE=/gpfs/gibbs/project/kleinstein/cj448/programs/updated_lh/linearham/linearham.sif
WORKDIR=/vast/palmer/scratch/kleinstein/cj448/vrc01
mkdir -p logs

DATASET=${1:? "Usage: sbatch run_linearham.sh <DATASET>"}

MCMC_ITERS=(10000 50000)

for MCMC_ITER in "${MCMC_ITERS[@]}"; do
    echo "Running dataset=$DATASET iter=$MCMC_ITER"

    apptainer exec --bind /vast/palmer/scratch/kleinstein/cj448/vrc01:/linearham/work \
        $APPTAINER_IMAGE \
        python3 /linearham/work/combined.py \
        --dataset $DATASET \
        --mcmc_iter $MCMC_ITER \
        > logs/lh_t${DATASET}_m${MCMC_ITER}.out 2>&1 \
        || echo \"FAILED: d${DATASET} m${MCMC_ITER}\" >> logs/failed_jobs_single.txt; \

done
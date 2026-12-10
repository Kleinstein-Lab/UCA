#!/bin/bash

METHOD="simble" # or "bcr-phylo"
SIM_TYPE="normal" # or "ns"
APPTAINER_IMAGE=.../.../linearham.sif

TIMES=(100 150 200 250 300 350 400)
MCMC_ITERS=(10000 50000)

mkdir -p logs

for TIME in "${TIMES[@]}"; do
    for MCMC_ITER in "${MCMC_ITERS[@]}"; do
        echo "for CLONE in \$(seq 0 99); do \
            apptainer exec --bind .../.../linearham:/linearham/work \
            $APPTAINER_IMAGE \
            python3 /linearham/work/combined.py \
            --method $METHOD \
            --sim_type $SIM_TYPE \
            --clone \$CLONE \
            --time $TIME \
            --mcmc_iter $MCMC_ITER \
            > logs/lh_heavy_t${TIME}_c\${CLONE}_m${MCMC_ITER}.out 2>&1 \
            || echo \"FAILED: heavy t${TIME} c\${CLONE} m${MCMC_ITER}\" >> logs/failed_jobs.txt; \
            done"
    done
done

for TIME in "${TIMES[@]}"; do
    for MCMC_ITER in "${MCMC_ITERS[@]}"; do
        echo "for CLONE in \$(seq 0 99); do \
            apptainer exec --bind .../.../linearham:/linearham/work \
            $APPTAINER_IMAGE \
            python3 /linearham/work/combined.py \
            --method $METHOD \
            --sim_type $SIM_TYPE \
            --clone \$CLONE \
            --time $TIME \
            --mcmc_iter $MCMC_ITER \
            --light \
            > logs/lh_light_t${TIME}_c\${CLONE}_m${MCMC_ITER}.out 2>&1 \
            || echo \"FAILED: light t${TIME} c\${CLONE} m${MCMC_ITER}\" >> logs/failed_jobs.txt; \
            done"
    done
done

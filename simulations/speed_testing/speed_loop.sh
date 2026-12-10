#!/usr/bin/env bash
#SBATCH --output=logs/slurm_%j.out
#SBATCH --time=7-0:00:00
#SBATCH --nodes=1
#SBATCH --nodelist=r105u04n04

if [ -z "$1" ] || [ -z "$2" ]; then
    echo "Usage: $0 <subsample_size> <mcmc_iter>"
    echo "Valid subsample sizes: 1 10 25 50"
    echo "Valid mcmc_iters: 10000 50000"
    exit 1
fi

VALID_SIZES=(1 10 25 50)
VALID_ITERS=(10000 50000)
SUBSAMPLE_SIZE=$1
MCMC_ITER=$2

# Validate subsample size
VALID=false
for SIZE in "${VALID_SIZES[@]}"; do
    if [ "$SUBSAMPLE_SIZE" -eq "$SIZE" ]; then
        VALID=true
        break
    fi
done
if [ "$VALID" = false ]; then
    echo "ERROR: Invalid subsample_size '$SUBSAMPLE_SIZE'. Must be one of: ${VALID_SIZES[*]}"
    exit 1
fi

# Validate mcmc_iter
VALID=false
for ITER in "${VALID_ITERS[@]}"; do
    if [ "$MCMC_ITER" -eq "$ITER" ]; then
        VALID=true
        break
    fi
done
if [ "$VALID" = false ]; then
    echo "ERROR: Invalid mcmc_iter '$MCMC_ITER'. Must be one of: ${VALID_ITERS[*]}"
    exit 1
fi

METHOD="bcr_phylo"
SIM_TYPE="normal"
APPTAINER_IMAGE=.../.../linearham.sif
WORK_DIR=.../.../speed_table/linearham

mkdir -p logs

scontrol update JobId=$SLURM_JOB_ID Name=lh_s${SUBSAMPLE_SIZE}_m${MCMC_ITER} 2>/dev/null

echo "Starting speed_loop: subsample_size=${SUBSAMPLE_SIZE}, mcmc_iter=${MCMC_ITER}"
echo "Timestamp: $(date)"

# --- Run all clones ---
for CLONE in $(seq 1 50); do
    echo "Running clone ${CLONE}/50..."
    apptainer exec --bind ${WORK_DIR}:/linearham/work \
    $APPTAINER_IMAGE \
    python3 /linearham/work/combined.py \
        --method $METHOD \
        --sim_type $SIM_TYPE \
        --clone $CLONE \
        --subsample_size $SUBSAMPLE_SIZE \
        --mcmc_iter $MCMC_ITER \
        > logs/lh_s${SUBSAMPLE_SIZE}_c${CLONE}_m${MCMC_ITER}.out 2>&1 \
        || echo "FAILED: s${SUBSAMPLE_SIZE} c${CLONE} m${MCMC_ITER}" >> logs/failed_jobs.txt
done

echo "All clones complete. Aggregating timing..."
echo "Timestamp: $(date)"

# --- Aggregate timing ---
python3 ${WORK_DIR}/aggregate_timing.py $WORK_DIR $SUBSAMPLE_SIZE $MCMC_ITER

echo "Done. Timestamp: $(date)"

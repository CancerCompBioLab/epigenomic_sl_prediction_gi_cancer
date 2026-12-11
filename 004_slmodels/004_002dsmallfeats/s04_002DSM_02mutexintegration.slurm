#!/usr/bin/env bash

#SBATCH --output=log/02%x_%A_%a.log
#SBATCH --error=err/02%x_%A_%a.err
#SBATCH --array=1-150%30
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --time=00:30:00
#SBATCH --mem=10G

#SBATCH --mail-type=BEGIN,END,FAIL

### ... CANCER TYPE SET ------------------------------------------------------------------------------------------------
cancerTypes=("HNSC" "ESCA_AC" "ESCA_SCC" "STAD" "LIHC" "CHOL" "PAAD" "COAD" "READ" "COADREAD")

### ... ARGUMENTS ------------------------------------------------------------------------------------------------------
SR="${SR:-}" # To add:  --export=SR="--sr"
echo "SR mode: ${SR:+ON}${SR:-OFF}"


### ... 1. MUTEX paths -------------------------------------------------------------------------------------------------
SIF_IMAGE=${SIF_IMAGE:-synleth.sif}
PROJECT_DIR=${PROJECT_DIR:-$(pwd)}


for cancer in "${cancerTypes[@]}"
  do
    echo "Processing path ${SLURM_ARRAY_TASK_ID} for ${cancer}"
    echo "error_file: path ${SLURM_ARRAY_TASK_ID} for ${cancer}" >&2
    
    singularity exec --bind "$PROJECT_DIR" \
    "$SIF_IMAGE" \
    Rscript /004_002dsmallfeats/04_002DSM_02mutex_integration.R \
    --cancer "$cancer" ${SR:+$SR}

  done


### ============================================== HOW TO RUN ==========================================================
### sbatch -J "DSM_MUTEX" --export=SR="--sr" 004_002dsmallfeats/s04_002DSM_02mutexintegration.slurm
### sbatch -J "DSM_MUTEX" 004_002dsmallfeats/s04_002DSM_02mutexintegration.slurm

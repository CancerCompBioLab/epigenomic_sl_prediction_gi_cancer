#!/usr/bin/env bash


#SBATCH --output=log/02dsm_%x_%j.log
#SBATCH --error=err/02dsm_%x_%j.err

#SBATCH --partition=short
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --time=00:15:00
#SBATCH --mem=5G

#SBATCH --mail-type=BEGIN,END,FAIL


### ================= RESOURCES ====================
# 1. DSM split:          2 CPU, 20 min,  5G
# 1.  A. Plot DSM split: 2 CPU,  5 min,  5G
# 2. MUTEX labels:       (see dedicated .sh script)
# 3. Features + DSM:     2 CPU, 20 min, 20G (array)
# 4. Cleanup:            2 CPU,  2 min,  2G
# 5. Update:             2 CPU, 15 min,  5G
### ================================================

# Array usage example:
#   #SBATCH --error=err/%x_%A_%a.err
#   #SBATCH --output=log/%x_%A_%a.log
#   #SBATCH --array=0-9%10

### ... CANCER TYPE SET ------------------------------------------------------------------------------------------------
cancerTypes=("HNSC" "ESCA_AC" "ESCA_SCC" "STAD" "LIHC" "CHOL" "PAAD" "COAD" "READ" "COADREAD")

### ... ARGUMENTS ------------------------------------------------------------------------------------------------------
STEP="${STEP:-split}"   # split | plot | mutex | merge | cleanup | update
SR="${SR:-}" # To add:  --export=SR="--sr"

### ... ARGUMENTS SAFETY CHECKS ----------------------------------------------------------------------------------------
if [ ${#cancerTypes[@]} -eq 0 ]; then
  echo "ERROR: cancerTypes not defined." >&2
  exit 1
fi

echo "Running STEP: $STEP"
echo "SR mode: ${SR:+ON}${SR:-OFF}"


SIF_IMAGE=${SIF_IMAGE:-synleth.sif}
PROJECT_DIR=${PROJECT_DIR:-$(pwd)}

### ... 1. DSM splits --------------------------------------------------------------------------------------------------
if [ "$STEP" == "split" ]; then

  for cancer in "${cancerTypes[@]}"; do
    echo "Run DSM split for ${cancer}"
    echo "error_file: run DSM split for ${cancer}" >&2

    singularity exec --bind "$PROJECT_DIR" \
    "$SIF_IMAGE" \
    Rscript /004_002dsmallfeats/04_002DSM_01split.R \
    --cancer "$cancer" ${SR:+$SR}

  done
fi

### ... 1. DSM splits BE -----------------------------------------------------------------------------------------------
if [ "$STEP" == "splitBE" ]; then

  for cancer in "${cancerTypes[@]}"; do
    echo "Run DSM split for ${cancer}"
    echo "error_file: run DSM split for ${cancer}" >&2

    singularity exec --bind "$PROJECT_DIR" \
    "$SIF_IMAGE" \
    Rscript /004_002dsmallfeats/04_002DSM_01split_BE.R \
    --cancer "$cancer" ${SR:+$SR}

  done
fi

### ... 1A. Plot DSM splits --------------------------------------------------------------------------------------------
if [ "$STEP" == "plot" ]; then

  for cancer in "${cancerTypes[@]}"; do
    echo "Plot DSM split for ${cancer}"
    echo "error_file: plot DSM split for ${cancer}" >&2

    singularity exec --bind "$PROJECT_DIR" \
    "$SIF_IMAGE" \
    Rscript /004_002dsmallfeats/04_002DSM_01split_plot.R \
    --cancer "$cancer" ${SR:+$SR}

  done
fi

### ... 2. MUTEX LABELS ------------------------------------------------------------------------------------------------
###     Run directly 04_002DSM_02run_mutexintegration.sh that calls 04_002DSM_02mutex_integration.R
# if [ "$STEP" == "mutex" ]; then
# 
#   echo "Run MUTEX labels pipeline"
#   echo "error_file: run MUTEX labels pipeline" >&2
# 
#   sbatch /004_002dsmallfeats/s04_002DSM_02mutexintegration.slurm
# fi

### ... 3. MERGE ALL FEATURE LABELS: array -----------------------------------------------------------------------------
if [ "$STEP" == "merge" ]; then

  if [ -z "${SLURM_ARRAY_TASK_ID+x}" ]; then
    echo "ERROR: SLURM_ARRAY_TASK_ID not set. Run as array job." >&2
    exit 1
  fi

  cancer="${cancerTypes[$SLURM_ARRAY_TASK_ID]}"

  echo "Run FEATURES + DSM for ${cancer}"
  echo "error_file: run FEATURES + DSM for ${cancer}" >&2

  singularity exec --bind "$PROJECT_DIR" \
  "$SIF_IMAGE" \
  Rscript /004_002dsmallfeats/04_002DSM_03merge.R \
  --cancer "$cancer" ${SR:+$SR}
fi

### ... 4. CLEANUP -----------------------------------------------------------------------------------------------------
if [ "$STEP" == "cleanup" ]; then

  for cancer in "${cancerTypes[@]}"; do
    echo "Cleanup MUTEX intermediate files for ${cancer}"
    echo "error_file: cleanup MUTEX files for ${cancer}" >&2

    singularity exec --bind "$PROJECT_DIR" \
    "$SIF_IMAGE" \
    Rscript /004_002dsmallfeats/04_002DSM_04cleanup.R \
    --cancer "$cancer" ${SR:+$SR}

  done
fi


### ... 5. UPDATE ------------------------------------------------------------------------------------------------------
if [ "$STEP" == "update" ]; then

  for cancer in "${cancerTypes[@]}"; do
    echo "Update DSM-Feature table for ${cancer}"
    echo "error_file: update DSM-Feature table for ${cancer}" >&2

    singularity exec --bind "$PROJECT_DIR" \
    "$SIF_IMAGE" \
    Rscript /004_002dsmallfeats/04_002DSM_05update_feature.R \
    --cancer "$cancer" --feature "$feature" ${SR:+$SR}

  done
fi

### ... 6. DSM splits BE -----------------------------------------------------------------------------------------------
if [ "$STEP" == "labelsBE" ]; then

  for cancer in "${cancerTypes[@]}"; do
    echo "Run DSM BE labels for ${cancer}"
    echo "error_file: run DSM BE labels for ${cancer}" >&2

    singularity exec --bind "$PROJECT_DIR" \
    "$SIF_IMAGE" \
    Rscript /004_002dsmallfeats//04_002DSM_06BE.R \
    --cancer "$cancer" ${SR:+$SR}

  done
fi


### ============================================== HOW TO RUN ==========================================================
## 1. DSM split:               sbatch -J "DSMsplit" --export=STEP="split",SR="--sr" 004_002dsmallfeats/s04_DSMsplitfeatures.slurm
## 1. DSM split BE:            sbatch -J "DSMsplit" --export=STEP="splitBE" 004_002dsmallfeats/s04_002dsmallfeats.slurm
## 1. DSM split:               sbatch -J "DSMsplit" --export=STEP="split" 004_002dsmallfeats/s04_002dsmallfeats.slurm
## 1. Plot splits:             sbatch -J "plot_DSMsplit" --export=STEP="plot" 004_002dsmallfeats/s04_002dsmallfeats.slurm
## 2. MUTEX labels:            sbatch -J "mutex_integrate" --export=STEP="mutex" 004_002dsmallfeats/s04_002dsmallfeats.slurm
## 3. Merge all (array flag):  sbatch -J "merge" --array=0-9%10 --export=STEP="merge" 004_002dsmallfeats/s04_002dsmallfeats.slurm
## 3. Merge all:               sbatch -J "merge" --export=STEP="merge" 004_002dsmallfeats/s04_002dsmallfeats.slurm
## 4. Cleanup:                 sbatch -J "cleanup" --export=STEP="cleanup" 004_002dsmallfeats/s04_002dsmallfeats.slurm
## 5. Update:                  sbatch -J "update" --export=STEP="update",feature="/PATHS/paths_WP" 004_002dsmallfeats/s04_002dsmallfeats.slurm
## 6. BE:                      sbatch -J "labelsBE" --export=STEP="labelsBE" 004_002dsmallfeats/s04_002dsmallfeats.slurm


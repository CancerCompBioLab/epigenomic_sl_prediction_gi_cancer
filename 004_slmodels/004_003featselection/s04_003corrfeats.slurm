#!/usr/bin/env bash

#SBATCH --output=log/03%x_%A_%a.log
#SBATCH --error=err/03%x_%A_%a.err

#SBATCH --array=0-9%10
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --time=01:00:00
#SBATCH --mem=1G

#SBATCH --mail-type=BEGIN,END,FAIL

### ==== RESOURCES =====
# 2 CPUs, 1h, 1GB 
### ====================

# Array usage example:
#   #SBATCH --array=0-9%10
#   #SBATCH --output=log/%x_%A_%a.log
#   #SBATCH --error=err/%x_%A_%a.err


### ... CANCER TYPE SET ------------------------------------------------------------------------------------------------
cancerTypes=("HNSC" "ESCA_AC" "ESCA_SCC" "STAD" "LIHC" "CHOL" "PAAD" "COAD" "READ" "COADREAD")

### ... ARGUMENTS ------------------------------------------------------------------------------------------------------
SR="${SR:-}" # To add:  --export=SR="--sr"
echo "SR mode: ${SR:+ON}${SR:-OFF}"


### ... 1. RUN CORR ----------------------------------------------------------------------------------------------------
SIF_IMAGE=${SIF_IMAGE:-synleth.sif}
PROJECT_DIR=${PROJECT_DIR:-$(pwd)}

cancer="${cancerTypes[$SLURM_ARRAY_TASK_ID]}"

echo "Run CORR feature selection for ${cancer}"
echo "error_file: run CORR feature selection for ${cancer}" >&2


singularity exec --bind "$PROJECT_DIR" \
"$SIF_IMAGE" \
Rscript /004_003featselection/04_003feat_02corr.R \
--cancer "$cancer" ${SR:+$SR}

# ==================================== HOW TO RUN =======================================
# sbatch -J "corr_global" --export=SR="--sr" 004_003featselection/s04_003corrfeats.slurm
# sbatch -J "corr_global" 004_003featselection/s04_003corrfeats.slurm

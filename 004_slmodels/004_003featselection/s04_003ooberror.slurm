#!/usr/bin/env bash

#SBATCH --output=log/03%x_%A_%a.log
#SBATCH --error=err/03%x_%A_%a.err

#SBATCH --array=0-9%10
#SBATCH --partition=long
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --time=2-00:00:00
#SBATCH --mem=5G

#SBATCH --mail-type=BEGIN,END,FAIL

### ==================== RESOURCES =====================
# General:       6 CPUs, 12h (<3h per weight), 5 GB RAM
# DSM1 (bigger): 6 CPUs, 2d (<3h per weight?), 5 GB RAM
### ====================================================

# Array usage example:
#   #SBATCH --array=0-9%10
#   #SBATCH --output=log/%x_%A_%a.log
#   #SBATCH --error=err/%x_%A_%a.err


### ... CANCER TYPE SET ------------------------------------------------------------------------------------------------
cancerTypes=("HNSC" "ESCA_AC" "ESCA_SCC" "STAD" "LIHC" "CHOL" "PAAD" "COAD" "READ" "COADREAD")

### ... ARGUMENTS ------------------------------------------------------------------------------------------------------
DSM="${DSM:-DSM3}"
SR="${SR:-}" # To add:  --export=SR="--sr"

### ... ARGUMENTS SAFETY CHECKS ----------------------------------------------------------------------------------------
if [ ${#cancerTypes[@]} -eq 0 ]; then
  echo "ERROR: cancerTypes not defined." >&2
  exit 1
fi

if [[ "$DSM" != "DSM1" && "$DSM" != "DSM2" && "$DSM" != "DSM3" ]]; then
  echo "ERROR: DSM must be DSM1, DSM2, or DSM3" >&2
  exit 1
fi

echo "DSM mode: $DSM"
echo "SR mode: ${SR:+ON}${SR:-OFF}"


### ... 1. RUN OOB ERROR -----------------------------------------------------------------------------------------------
SIF_IMAGE=${SIF_IMAGE:-synleth.sif}
PROJECT_DIR=${PROJECT_DIR:-$(pwd)}

cancer="${cancerTypes[$SLURM_ARRAY_TASK_ID]}"

echo "Run OOB ERROR for ${cancer} (${DSM})"
echo "error_file: run OOB ERROR for ${cancer} (${DSM})" >&2

singularity exec --bind "$PROJECT_DIR" \
"$SIF_IMAGE" \
Rscript /004_003featselection/04_003feat_03familyOOB.R \
--cancer "$cancer" --dsm "$DSM" ${SR:+$SR}

# ========================================= HOW TO RUN ============================================
# sbatch -J "OOBerror" --export=DSM="DSM3",SR="--sr" 004_003featselection/s04_003ooberror.slurm
# sbatch -J "OOBerror" --export=DSM="DSM3" 004_003featselection/s04_003ooberror.slurm



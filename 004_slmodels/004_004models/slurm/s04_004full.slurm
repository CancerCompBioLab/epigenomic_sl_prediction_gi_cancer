#!/usr/bin/env bash

#SBATCH --output=log/%x_%A_%a.log
#SBATCH --error=err/%x_%A_%a.err

#SBATCH --array=0-9%3
#SBATCH --partition=long
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --time=1-00:00:00
#SBATCH --mem=4G

#SBATCH --mail-type=END,FAIL

### ======= RESOURCES =========
###   RF    6 CPU, 1d,    4GB
### EN/XGB  6 CPU,    5h, 4GB
### ===========================

# Array usage example:
#   #SBATCH --array=0-9%10
#   #SBATCH --output=log/%x_%A_%a.log
#   #SBATCH --error=err/%x_%A_%a.err

## Account for DSM split: array simultaneous jobs set to 1, 3 running, one per each DSM
## So adjust based on MAX jobs in launch script and array setting: 3 arrays x 3 DSM = 9 max

### ... 0. RESOLVE PATHS -----------------------------------------------------------------------------------------------

### ... 1. CANCER TYPE SET ---------------------------------------------------------------------------------------------
cancerTypes=("HNSC" "ESCA_AC" "ESCA_SCC" "STAD" "LIHC" "CHOL" "PAAD" "COAD" "READ" "COADREAD")

### ... 2. ARGUMENTS ---------------------------------------------------------------------------------------------------
cancer="${cancerTypes[$SLURM_ARRAY_TASK_ID]}"

learner="${learner:-RF}"
DSM="${dsm:-DSM3}"
SR="${SR:-}"

W="${W:-notW}"
if [[ "$W" == "notW" ]]; then
  W=""
fi

### ... 3. SAFETY CHECKS -----------------------------------------------------------------------------------------------
if [ ${#cancerTypes[@]} -eq 0 ]; then
  echo "ERROR: cancerTypes not defined." >&2
  exit 1
fi

if [ "$SLURM_ARRAY_TASK_ID" -ge "${#cancerTypes[@]}" ]; then
  echo "ERROR: SLURM_ARRAY_TASK_ID out of range"
  exit 1
fi


### ... 4. RUN MODEL ---------------------------------------------------------------------------------------------------
echo "======================================"
echo "RUN CONFIGURATION"
echo "--------------------------------------"
echo "Cancer : $cancer"
echo "Approach : FULL"
echo "Model  : ${model:-NA}"
echo "Learner: $learner"
echo "DSM    : $DSM"
echo "Weight : ${W:-notW}"
echo "SR     : ${SR:+ON}${SR:-OFF}"
echo "======================================"

echo "Running job: FULL_${learner}_${DSM}_${W:-notW}" >&2


SIF_IMAGE=${SIF_IMAGE:-synleth.sif}
PROJECT_DIR=${PROJECT_DIR:-$(pwd)}

singularity exec --bind "$PROJECT_DIR" \
"$SIF_IMAGE" \
Rscript "$PROJECT_DIR/004_004models/04_004full.R" \
  --cancer "$cancer" \
  --learner "$learner" \
  --dsm "$DSM" \
  ${W:+--weight "$W"} \
  ${SR:+$SR}


### ... 5.  HOW TO RUN -------------------------------------------------------------------------------------------------
# sbatch -J "FULL_RF_DSM3_SR" --export=learner="RF",dsm="DSM3",SR="--sr" 004_004models/slurm/s04_004full.slurm
# sbatch -J "FULL_XGB_DSM3" --export=learner="XGB",dsm="DSM3" 004_004models/slurm/s04_004full.slurm
# sbatch -J "FULL_RF_DSM3" --export=learner="RF",dsm="DSM3" 004_004models/slurm/s04_004full.slurm


#!/usr/bin/env bash

#SBATCH --output=log/%x_%A_%a.log
#SBATCH --error=err/%x_%A_%a.err

#SBATCH --array=0-9%10
#SBATCH --partition=long
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --time=4:00:00
#SBATCH --mem=4G

#SBATCH --mail-type=END,FAIL

### ===== RESOURCES =======
###    6 CPU, 4h, 4GB
### =======================

# Array usage example:
#   #SBATCH --array=0-9%10
#   #SBATCH --output=log/%x_%A_%a.log
#   #SBATCH --error=err/%x_%A_%a.err

### ... 0. RESOLVE PATHS -----------------------------------------------------------------------------------------------

### ... 1. CANCER TYPE SET ---------------------------------------------------------------------------------------------
cancerTypes=("HNSC" "ESCA_AC" "ESCA_SCC" "STAD" "LIHC" "CHOL" "PAAD" "COAD" "READ" "COADREAD")

### ... 2. ARGUMENTS ---------------------------------------------------------------------------------------------------
valid_models=( ## 20 active models out of 46 total models

  M0_dSL M0_base M0_dSL_A M0_base_A
  M1_DE M1_P M1_A M1_C # M1_M
  # # M2_DE_P M2_DE_A M2_DE_M M2_DE_C
  # # M2_P_A M2_P_M M2_P_C
  # # M2_A_M M2_A_C
  # # M2_M_C
  # # M3_DE_P_A M3_DE_P_M M3_DE_P_C
  # # M3_DE_A_M M3_DE_A_C M3_DE_M_C
  # # M3_P_A_M M3_P_A_C M3_P_M_C
  # # M3_A_M_C
  M4_noM # M4_noDE M4_noP M4_noA M4_noC
  # # M5_ALL
  M6_MUTEX_1vs1 M6_MUTEX_4vs4 M6_MUTEX_4vs1
  M6_MUTEX_sUU M6_MUTEX_sOO M6_MUTEX_sUO M6_MUTEX_sOU
  M7_ALL_M_1vs1 M7_ALL_M_4vs4 M7_ALL_M_sUU M7_ALL_M_sOO
  M7_ALL_M_4vs1 M7_ALL_M_sUO M7_ALL_M_sOU
  
  M4_noDE M4_noP M4_noA M4_noC
  
  )

cancer="${cancerTypes[$SLURM_ARRAY_TASK_ID]}"

model="${model:?ERROR: model not defined}"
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

if [[ ! " ${valid_models[*]} " =~ " ${model} " ]]; then
  echo "ERROR: invalid model '$model'"
  echo "Valid models:"
  printf '%s\n' "${valid_models[@]}"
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
echo "Approach : FEAT EXPLORE"
echo "Model  : ${model:-NA}"
echo "Learner: $learner"
echo "DSM    : $DSM"
echo "Weight : ${W:-notW}"
echo "SR     : ${SR:+ON}${SR:-OFF}"
echo "======================================"

echo "Running job: ${model}_${learner}_${DSM}_${W:-notW}" >&2

SIF_IMAGE=${SIF_IMAGE:-synleth.sif}
PROJECT_DIR=${PROJECT_DIR:-$(pwd)}

singularity exec --bind "$PROJECT_DIR" \
"$SIF_IMAGE" \
Rscript "$PROJECT_DIR/004_004models/04_004featexplore.R" \
  --cancer "$cancer" \
  --model "$model" \
  --learner "$learner" \
  --dsm "$DSM" \
  ${W:+--weight "$W"} \
  ${SR:+$SR}


### ... 5.  HOW TO RUN -------------------------------------------------------------------------------------------------
# sbatch -J "FEATEX_RF_DSM3_SR" --export=learner="RF",dsm="DSM3",model="M0_base",SR="--sr" \
#   004_004models/slurm/s04_004featexplore.slurm
# 
# sbatch -J "FEATEX_RF_DSM3_W5" --export=learner="RF",dsm="DSM3",model="M0_base",W="W5" \
#   004_004models/slurm/s04_004featexplore.slurm
#   
# sbatch -J "FEATEX_RF_DSM3" --export=learner="RF",dsm="DSM3",model="M0_base" \
#   004_004models/slurm/s04_004featexplore.slurm




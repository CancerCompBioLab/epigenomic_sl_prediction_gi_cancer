#!/usr/bin/env bash

#SBATCH --output=log/%x_%A_%a.log
#SBATCH --error=err/%x_%A_%a.err

#SBATCH --array=0-9%10
#SBATCH --partition=long
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --time=1-12:00:00
#SBATCH --mem=4G

#SBATCH --mail-type=END,FAIL

### ===== RESOURCES =======
###  RF       6 CPU, 12h, 4GB
###  XGB/EN   6 CPU, 3h, 4GB
### =======================

# Array usage example:
#   #SBATCH --array=0-9%10
#   #SBATCH --output=log/%x_%A_%a.log
#   #SBATCH --error=err/%x_%A_%a.err

### ... 0. RESOLVE PATHS -----------------------------------------------------------------------------------------------

### ... 1. CANCER TYPE SET ---------------------------------------------------------------------------------------------
cancerTypes=("HNSC" "ESCA_AC" "ESCA_SCC" "STAD" "LIHC" "CHOL" "PAAD" "COAD" "READ" "COADREAD")

### ... 2. ARGUMENTS ---------------------------------------------------------------------------------------------------
# valid_models=( ## 40
#   GEN_basic_cp GEN_basic_kr EPI_basic
#   GEN_coexpr_cp GEN_coexpr_kr EPI_coexpr
#   GEN_expr_cp GEN_expr_kr EPI_expr
#   GEN_expr_cp_coexpr GEN_expr_kr_coexpr EPI_expr_coexpr
#   EPI_full
#   GEN_nomet
#   GEN_no_metexpr EPI_met EPI_metexpr
#   GEN_mutex_no_metexpr EPI_mutex_metexpr EPI_crgs # EPI_crgs: only RF 
#   GEN_path_small GEN_path_large HYB_path_small HYB_path_large
#   GEN_basic_small GEN_basic_large HYB_basic_small HYB_basic_large
#   GEN_coexpr_small GEN_coexpr_large HYB_coexpr_small HYB_coexpr_large
#   GEN_expr_small GEN_expr_large HYB_expr_small HYB_expr_large
#   GEN_expr_small_coexpr GEN_expr_large_coexpr HYB_expr_small_coexpr HYB_expr_large_coexpr)

valid_models=( ## 40
  # GEN_basic_cp GEN_basic_kr EPI_basic
  # GEN_coexpr_cp GEN_coexpr_kr EPI_coexpr
  # GEN_expr_cp GEN_expr_kr EPI_expr
  # GEN_expr_cp_coexpr GEN_expr_kr_coexpr EPI_expr_coexpr
  # EPI_full
  # GEN_nomet
  # GEN_no_metexpr EPI_met EPI_metexpr
  # GEN_mutex_no_metexpr EPI_mutex_metexpr
  # Done:
  # GEN_path_large
  # HYB_path_small
  # HYB_path_large
  # GEN_basic_small
  # GEN_basic_large
  # GEN_coexpr_large
  # HYB_coexpr_small
  # HYB_coexpr_large
  # GEN_expr_small
  # GEN_expr_large  
  GEN_coexpr
  GEN_expr_coexpr
  
  # Missing some:
  # EPI_crgs # EPI_crgs: only RF 
  # GEN_path_small
  # GEN_coexpr_small
  # HYB_basic_small
  # HYB_expr_small

  # Full rerun:
  # HYB_basic_large
  # HYB_expr_large
  # GEN_expr_small_coexpr GEN_expr_large_coexpr HYB_expr_small_coexpr HYB_expr_large_coexpr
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
echo "Approach : GENOMIC vs EPIGENOMIC"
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
Rscript "$PROJECT_DIR/004_004models/04_004epigenomic.R" \
  --cancer "$cancer" \
  --model "$model" \
  --learner "$learner" \
  --dsm "$DSM" \
  ${W:+--weight "$W"} \
  ${SR:+$SR}


### ... 5.  HOW TO RUN -------------------------------------------------------------------------------------------------
# sbatch -J "EPIGEN_RF_DSM3_SR_EPI_basic_cp" --export=learner="RF",dsm="DSM3",model="EPI_basic_cp",SR="--sr" \
#   004_004models/slurm/s04_004epigenomic.slurm
# 
# sbatch -J "EPIGEN_XGB_DSM3_EPI_basic_cp" --export=learner="XGB",dsm="DSM3",model="EPI_basic_cp" \
#   004_004models/slurm/s04_004epigenomic.slurm
#
# sbatch -J "EPIGEN_RF_DSM3_GEN_basic_cp" --export=learner="RF",dsm="DSM3",model="GEN_basic_cp" \
#   004_004models/slurm/s04_004epigenomic.slurm
# 
# sbatch -J "EPIGEN_RF_DSM3_EPI_basic_cp" --export=learner="RF",dsm="DSM3",model="EPI_basic_cp" \
#   004_004models/slurm/s04_004epigenomic.slurm
# 



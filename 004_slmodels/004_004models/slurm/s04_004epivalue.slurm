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
valid_models=( ## 52
  # # GEN_basic_cp_DEAmet GEN_basic_cp_MUTEXmet
  # GEN_basic_cp_CRGS GEN_basic_cp_ATAC
  # GEN_basic_kr_DEAmet GEN_basic_kr_MUTEXmet GEN_basic_kr_CRGS GEN_basic_kr_ATAC
  # GEN_coexpr_cp_DEAmet GEN_coexpr_cp_MUTEXmet GEN_coexpr_cp_CRGS GEN_coexpr_cp_ATAC
  # GEN_coexpr_kr_DEAmet GEN_coexpr_kr_MUTEXmet GEN_coexpr_kr_CRGS GEN_coexpr_kr_ATAC
  # GEN_expr_cp_DEAmet GEN_expr_cp_MUTEXmet GEN_expr_cp_CRGS GEN_expr_cp_ATAC
  # GEN_expr_kr_DEAmet GEN_expr_kr_MUTEXmet GEN_expr_kr_CRGS GEN_expr_kr_ATAC
  # GEN_cp_expr_coexpr_DEAmet GEN_cp_expr_coexpr_MUTEXmet GEN_cp_expr_coexpr_CRGS GEN_cp_expr_coexpr_ATAC
  # GEN_kr_expr_coexpr_DEAmet GEN_kr_expr_coexpr_MUTEXmet GEN_kr_expr_coexpr_CRGS GEN_kr_expr_coexpr_ATAC
  # GEN_met_cp GEN_met_kr
  # GEN_metexpr_cp GEN_metexpr_kr
  # GEN_met_cp_CRGS GEN_met_kr_CRGS
  # GEN_metexpr_cp_CRGS GEN_metexpr_kr_CRGS
  # GEN_met_cp_ATAC GEN_met_kr_ATAC
  # GEN_metexpr_cp_ATAC GEN_metexpr_kr_ATAC
  # GEN_cp_CRGS_ATAC GEN_kr_CRGS_ATAC
  # GEN_EPI_basic_cp GEN_EPI_basic_kr
  # GEN_EPI_core_cp GEN_EPI_core_kr
  # GEN_EPI_global_cp GEN_EPI_global_kr
  
  # GEN_nomet_DEAmet GEN_nomet_MUTEXmet GEN_nomet_CRGS GEN_nomet_ATAC 
  # GEN_coexpr_DEAmet GEN_coexpr_MUTEXmet GEN_coexpr_CRGS GEN_coexpr_ATAC 
  # GEN_expr_DEAmet GEN_expr_MUTEXmet GEN_expr_CRGS GEN_expr_ATAC
  # GEN_expr_coexpr_DEAmet GEN_expr_coexpr_MUTEXmet GEN_expr_coexpr_CRGS GEN_expr_coexpr_ATAC 

  # GEN_met
  GEN_met_CRGS
  # GEN_met_ATAC 
  # GEN_CRGS_ATAC GEN_EPI_basic 
  # GEN_metexpr GEN_metexpr_CRGS GEN_metexpr_ATAC GEN_expr_CRGS_ATAC GEN_EPI_basicexpr GEN_EPI_global 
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
echo "Approach : EPIGENOMIC VALUE"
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
Rscript "$PROJECT_DIR/004_004models/04_004epivalue.R" \
  --cancer "$cancer" \
  --model "$model" \
  --learner "$learner" \
  --dsm "$DSM" \
  ${W:+--weight "$W"} \
  ${SR:+$SR}


### ... 5.  HOW TO RUN -------------------------------------------------------------------------------------------------
# sbatch -J "EPIVALUE_RF_DSM3_SR_GEN_basic_cp_DEAmet" --export=learner="RF",dsm="DSM3",model="GEN_basic_cp_DEAmet",SR="--sr" \
#   004_004models/slurm/s04_004epivalue.slurm
# 
# sbatch -J "EPIVALUE_XGB_DSM3_GEN_basic_cp_DEAmet" --export=learner="XGB",dsm="DSM3",model="GEN_basic_cp_DEAmet" \
#   004_004models/slurm/s04_004epivalue.slurm
#
# sbatch -J "epivalue_GEN_basic_cp_DEAmet_XGB_DSM1" --export=learner="XGB",dsm="DSM1",model="GEN_basic_cp_DEAmet" \
#   004_004models/slurm/s04_004epivalue.slurm
# 



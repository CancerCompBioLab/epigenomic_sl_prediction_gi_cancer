#!/usr/bin/env bash
# -*- mode: sh -*-

#SBATCH --output=log/01coexpr_bootstrap_%A_%a.log
#SBATCH --error=err/01coexpr_bootstrap_%A_%a.err
#SBATCH --array=0-9%10
#SBATCH --partition=long
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --cpus-per-task=2
#SBATCH --time=8-00:00:00
#SBATCH --mem=8G

### ======== RESOURCES ===========
# 1. Bootstrap: 2 CPU, 8d, 8G
### ==============================

#### Array usage example
#   #SBATCH --array=0-9%10
#   #SBATCH --output=log/aracne_%A_%a.log
#   #SBATCH --error=err/aracne_%A_%a.err


### ... CANCER TYPE SET ------------------------------------------------------------------------------------------------
cancerTypes=("HNSC" "ESCA_AC" "ESCA_SCC" "STAD" "LIHC" "CHOL" "PAAD" "COAD" "READ" "COADREAD")

echo "Run ARACNE for ${cancerTypes[$SLURM_ARRAY_TASK_ID]}"
echo "error_file: run ARACNE for ${cancerTypes[$SLURM_ARRAY_TASK_ID]}" >&2 # Directs to standard error

### ... 1. Run boostraps -----------------------------------------------------------------------------------------------
CANCER_TYPE=${cancerTypes[$SLURM_ARRAY_TASK_ID]} ./04_001coexpr_02bootstrap.sh

### ========================= HOW TO RUN ===========================
# Bootstrap: sbatch -J "bootstraps" s04_001coexpr_02bootstrap.slurm


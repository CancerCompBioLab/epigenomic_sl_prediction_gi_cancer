#!/usr/bin/env bash

################################################################################

## 0. Setup

## 0.1. Slurm setup

#SBATCH --output=log/in_%x_%j.log
#SBATCH --error=err/in_%x_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mail-type=END,FAIL





## 0.2. Bash setup

### ... path
path="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
### ... in conda environment
### Load conda if available
source "$(conda info --base)/etc/profile.d/conda.sh"
### ... stop if error (bash) 
set -e
### ... Checking arguments
# cancType=$1
# if [ -z "$cancType" ]; then
# echo "Cancer type not introduced"
# exit 1
# fi





################################################################################

## 2. Preparing input 

conda activate sl_input
echo "Conda environment activo: $CONDA_DEFAULT_ENV"

# echo "Preparing mutex input for $cancType..."
# 
# echo "Preparing expression input for $cancType..."
# Rscript $path/002_input_data/L_0006_exp_input.R $cancType
# echo "Preparing copy-number input for $cancType..."
# Rscript $path/002_input_data/L_0007_cnv_input.R $cancType
# # Rscript $path/002_input_data/L_0007.1_cnv_input.R $cancType
# echo "Preparing mutation input for $cancType..."
# Rscript $path/002_input_data/L_0008_mut_input.R $cancType
# #	Rscript $path/002_input_data/L_0008.1_mut_input.R $cancType
# echo "Preparing methylation input for $cancType..."
# Rscript $path/002_input_data/L_0009_met_input.R $cancType
# echo "Preparing pathway input for $cancType..."
# Rscript $path/002_input_data/L_0010_pathway_analysis.R $cancType
# 
# echo "Combining mutex inputs for $cancType..."
# Rscript $path/002_input_data/L_0011_combining_inputs.R $cancType
# #	Rscript $path/002_input_data/L_0011.1_combining_inputs.R $cancType
# 
# echo "Preparing mutex for $cancType..."
# Rscript $path/003_mutex_data/0012.1_preparing_mutex_TCGA.R $cancType
# Rscript $path/003_mutex_data/0012.2_preparing_mutex_MSK.R $cancType

### ... This is only ran once, after all GIAC cancer types have been processed
### ... It merges GIAC cancer types (GIAC-PANCAN) and COAD-READ (COADREAD)
#	Rscript $path/002_input_data/L_0013_merging_GIAC_inputs.R
#	Rscript $path/002_input_data/L_0013.1_merging_GIAC_inputs.R
Rscript $path/002_input_data/L_0013.2_merging_PANCAN_inputs.R






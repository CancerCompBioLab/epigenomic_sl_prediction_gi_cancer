#!/usr/bin/env bash

################################################################################

## 0. Setup

## 0.1. Slurm setup

#SBATCH --output=log/pp_%x_%j.log
#SBATCH --error=err/pp_%x_%j.err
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
cancType=$1
if [ -z "$cancType" ]; then
echo "Cancer type not introduced"
exit 1
fi





################################################################################

## 1. Preprocessing 

### ... Need to set an array to preprocess methylation data
array="450"
echo "Preprocessing data for $cancType and array $array"

conda activate sl_preprocess
echo "Conda environment activo: $CONDA_DEFAULT_ENV"

### ... This is only run once, it is useful for all cancer types
# Rscript $path/001_preprocessing_data/L_0000_cpg_annotation.R

# echo "Preprocessing Expression data for $cancType..."
# Rscript $path/001_preprocessing_data/L_0001_exp_preprocessing.R $cancType
# echo "Preprocessing Copy-Number data for $cancType..."
# Rscript $path/001_preprocessing_data/L_0002_cnv_preprocessing.R $cancType
# echo "Preprocessing MSK-MET Copy-Number data for $cancType..."
# Rscript $path/001_preprocessing_data/L_0002.1_cnv_preprocessing.R $cancType
echo "Preprocessing Mutation data for $cancType..."
Rscript $path/001_preprocessing_data/L_0003_mut_preprocessing.R $cancType
# echo "Preprocessing MSK-MET Mutation data for $cancType..."
# Rscript $path/001_preprocessing_data/L_0002.1_mut_preprocessing.R $cancType
# echo "Preprocessing Methylation data for $cancType..."
# Rscript $path/001_preprocessing_data/L_0004_met_preprocessing.R $cancType $array

# Rscript $path/001_preprocessing_data/L_0005_merging_sample_tables.R $cancType


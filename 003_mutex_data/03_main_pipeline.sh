#!/usr/bin/env bash

################################################################################

## 0. Setup

## 0.1. Slurm setup

#SBATCH --output=log/mtx_%x_%j.log
#SBATCH --error=err/mtx_%x_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mail-type=END,FAIL





## 0.2. Bash setup

### ... path
path="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
path_files="$( cd "$( dirname "${BASH_SOURCE[0]}" )/.." && pwd )"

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

echo "Searching route: $path_files/003_mutex_data/$cancType/mutex_combinations_path.rds"

### ... Is there methylation / pathway data? 
if [ -e "$path_files/003_mutex_data/$cancType/mutex_combinations_path.rds" ]; then
  path_exists=true
else
  path_exists=false
fi

echo "Searching route: $path_files/002_input_data/$cancType/Methylation/met_input_$cancType.tsv"

if [ -e "$path_files/002_input_data/$cancType/Methylation/met_input_$cancType.tsv" ]; then
  met_exists=true
else
  met_exists=false
fi

if [[ "$met_exists" == true ]]; then
  blocks_chunks=29
  merged_blocks_chunks=8
  all_merged_blocks_chunks=2
elif [[ "$met_exists" == false ]]; then
  blocks_chunks=8
  merged_blocks_chunks=2
  all_merged_blocks_chunks=1
fi

if [[ "$path_exists" == true ]]; then
  if [[ "$met_exists" == true ]]; then
    path_blocks_chunks=3
  elif [[ "$met_exists" == false ]]; then
    path_blocks_chunks=2
  fi
fi

### ... Blocks
omics_blocks=("U_O" "U_U" "O_O" "O_U")
omics_merged_blocks=("O_O, O_U" "O_O, U_O" "O_U, U_U" "U_O, U_U")
omics_sets=("U_O" "U_U" "O_O" "O_U" "O_O, O_U" "O_O, U_O" "O_U, U_U" "U_O, U_U" "O_O-O_U-U_O-U_U")
path_blocks=("U_A" "U_D" "O_A" "O_D")
path_merged_blocks=("O_A, U_A" "O_D, U_D")
path_sets=("U_A" "U_D" "O_A" "O_D" "O_A, U_A" "O_D, U_D")
available_cores=4




################################################################################

## 4. Running mutex

conda activate sl_input
echo "Conda environment activo: $CONDA_DEFAULT_ENV"

## 4.1. Mutex with OMICS
# 
# for comp in ${omics_blocks[@]}
# do
#   echo "Running $comp mutex for $cancType"
#   for chunk in $(seq 1 $blocks_chunks)
#   do
#     Rscript $path/003_mutex_data/0014.1_running_mutex_TCGA.R $cancType $comp $chunk $available_cores
#   done
# done
# 
# for comp in "${omics_merged_blocks[@]}"
# do
#   echo "Running $comp mutex for $cancType"
#   for chunk in $(seq 1 $merged_blocks_chunks)
# 	do
# 	  Rscript "$path/003_mutex_data/0014.1_running_mutex_TCGA.R" "$cancType" "$comp" "$chunk" $available_cores
# 	 done
# done
# 
# echo "Running 'O_O, O_U, U_O, U_U' mutex for $cancType"
# for chunk in $(seq 1 $all_merged_blocks_chunks)
# do
# 	Rscript "$path/003_mutex_data/0014.1_running_mutex_TCGA.R" "$cancType" "O_O, O_U, U_O, U_U" "$chunk" "$available_cores"
# done

### ... MSK MET MUTEX
# Rscript $path/003_mutex_data/0014.3_running_mutex_MSK.R


# ## 4.2. Mutex with PATHWAY
# if [ "$path_exists" == true ]; then
# 
#   for comp in ${path_blocks[@]}
#   do
#     echo "Running $comp mutex with pathways for $cancType"
#     for chunk in $(seq 1 $path_blocks_chunks)
#     do
#       echo "Running mutex with pathways for $cancType comp $comp chunk $chunk"
#       Rscript $path/003_mutex_data/0014.2_running_mutex_TCGA_pathway.R $cancType $comp $chunk $available_cores
#     done
#   done
# 
#   for comp in "${path_merged_blocks[@]}"
#   do
#   	echo "Running $comp mutex with pathways for $cancType"
#   	chunk=1
#   	Rscript $path/003_mutex_data/0014.2_running_mutex_TCGA_pathway.R $cancType "$comp" $chunk $available_cores
#   done
# 
# fi

## 4.3. Merging & sub-dividing mutex results

# echo "Merging mutex results for $cancType"
# for set in "${omics_sets[@]}"
# do
#   echo "Merging OMICS mutex results for $cancType, set $set"
#   Rscript $path/003_mutex_data/0015.1_merge_raw_pvals_TCGA.R $cancType "$set" "OMICS"
# done

# if [ "$path_exists" == true ]; then
# 
#   for set in "${path_sets[@]}"
#   do
#     echo "Merging PATHWAY mutex results for $cancType, set $set"
#     Rscript $path/003_mutex_data/0015.1_merge_raw_pvals_TCGA.R $cancType "$set" "PATH"
#   done
# 
# fi

############ EXTRA
# Rscript $path/003_mutex_data/check_chisq_singleomics_overlap.R


#!/usr/bin/env bash

#SBATCH --output=log/labels_%x_%j.log
#SBATCH --error=err/labels_%x_%j.err

#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=00:07:00 ## 3-12:00:00
#SBATCH --mem=8G

#SBATCH --mail-user=mjosefarina@vhio.net
#SBATCH --mail-type=BEGIN,END,FAIL

### ... JOBS details ---------------------------------------------------------------------------------------------------
### ... LABELS : 1, 7', 8G


### ... RUN ONCE!! -----------------------------------------------------------------------------------------------------
# echo "SLDB3 classification"
# singularity exec --bind /mnt/CCBdata/projects/SynthLeth/,/mnt/CCBdata/data/datasets/ \
# /mnt/CCBdata/projects/SynthLeth/000_scripts/synleth_arrow.sif Rscript 02_0001_sldb3_class.R


### ... RUN LABELS -----------------------------------------------------------------------------------------------------
### ... Set values
SR=("")

# cancerTypes=("COAD")
# cancerTypes=("COADREAD")
cancerTypes=("HNSC" "ESCA_AC" "ESCA_SCC" "STAD" "LIHC" "CHOL" "PAAD" "COAD" "READ" "COADREAD")

### ... Run
for cancer in ${cancerTypes[@]}
  do
      ### ... Labels and CV
      echo "Run TRAIN-TEST labels split for "$cancer""
      echo "error_file: run TRAIN-TEST labels split for "$cancer"" >&2 # Directs to standard error

      singularity exec --bind /mnt/CCBdata/projects/SynthLeth/,/mnt/CCBdata/data/datasets/ \
      /mnt/CCBdata/projects/SynthLeth/000_scripts/synleth_arrow.sif Rscript 02_0002_labels_cvclass_BE.R $cancer $SR # COAD

  done

## How to run: sbatch --mem 40G -J "train-test_split" --export=cancer="HNSC" s02_inputdata.sh
## How to run: sbatch -J "train-test_split" s02_inputdata.sh
## How to run: sbatch -J "train-test_split" --export=SR="" s02_inputdata.sh

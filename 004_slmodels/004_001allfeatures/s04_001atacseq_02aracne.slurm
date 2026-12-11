#!/usr/bin/env bash
# -*- mode: sh -*-

#SBATCH --output=log/01%x_%j.log                                                                                           
#SBATCH --error=err/01%x_%j.err

#SBATCH --partition=highmem                                                                                  
#SBATCH --nodes=1                                                                                                        
#SBATCH --ntasks=1                                                                                                       
#SBATCH --mail-type=BEGIN,END,FAIL                                                                                      
#SBATCH --cpus-per-task=14 #64                                                                                           
#SBATCH --time=1-00:00:00 #7                                                                                    
#SBATCH --mem=120G #50                                                                                                  
      
### ========= RESOURCES ===========
# ATAC aracne   14 CPU, 6d, 120G
### ===============================

echo "Run ARACNE"
echo "error_file: run ARACNE" >&2 # Directs to standard error

bash "004_001allfeatures/04_001atacseq_02aracne.sh"

### ============================== HOW TO RUN =================================
## sbatch -J "ATAC_aracne" 004_001allfeatures/s04_001atacseq_02aracne.slurm

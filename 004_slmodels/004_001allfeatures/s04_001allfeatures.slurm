#!/usr/bin/env bash
# -*- mode: sh -*-

#SBATCH --output=log/01feat_%x_%j.log
#SBATCH --error=err/01feat_%x_%j.err

#SBATCH --partition=long
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=120
#SBATCH --time=6-00:00:00
#SBATCH --mem=20G

#SBATCH --mail-type=BEGIN,END,FAIL


### =========== RESOURCES ===============
# DEA / dslDEA:   48 CPU,    1h30,   150G
# COEXPR:         58 CPU,    7h,      15G
# PATHS_interp:   20 CPU,     1h,      8G
# ENRICH:         40 CPU,     1h,     40G
# ATACseq inputs:  2 CPU,       20',  50G
# dslMUTEX:       48 CPU, 1d3h,       90G
# MUTEX inputs:    1 CPU,    13h,     50G
### =====================================
### ========= PATH RESOURCES ============
# crgs:         60 CPU,     2h,     12G
# CP:           60 CPU, 5d,         50G
# CPcrgs:       60 CPU, 5d,         12G
# KR:           60 CPU, 4d,         50G
# KRcrgs:       60 CPU, 4d,         10G
# KEGG:         60 CPU, 1d,         50G
# KEGG_MED:     60 CPU, 4d,         12G
# REACTOME:     60 CPU, 4d,         50G
# PID:          60 CPU,     5h,     12G
# BIOCARTA:     60 CPU,     5h,     12G
# WP:           60 CPU,     5h,     12G
# KEGGcrgs:     60 CPU, 1d,         50G
# KEGG_MEDcrgs: 60 CPU, 4d,         12G
# REACTOMEcrgs: 60 CPU, 4d,         50G
# PIDcrgs:      60 CPU, 1d,         12G
# BIOCARTAcrgs: 60 CPU,     5h,     12G
# WPcrgs:       60 CPU,     5h,     12G
### =====================================





### ... CANCER TYPE SET ------------------------------------------------------------------------------------------------
cancerTypes=("HNSC" "ESCA_AC" "ESCA_SCC" "STAD" "LIHC" "CHOL" "PAAD" "COAD" "READ" "COADREAD")

### ... ARGUMENTS SAFETY CHECKS ----------------------------------------------------------------------------------------
if [ -z "$feature" ]; then
  echo "ERROR: feature not defined. Use --export=feature=..." >&2
  exit 1
fi

if [ ${#cancerTypes[@]} -eq 0 ]; then
  echo "ERROR: cancerTypes not defined." >&2
  exit 1
fi

### ... Optional args (may be empty)
event="${event:-}"
mode="${mode:-}"


### ... RUN FEATURES ---------------------------------------------------------------------------------------------------
SIF_IMAGE=${SIF_IMAGE:-synleth.sif}
PROJECT_DIR=${PROJECT_DIR:-$(pwd)}


for cancer in "${cancerTypes[@]}"; do
  echo "Run ${feature} for ${cancer}"
  echo "error_file: run ${feature} for ${cancer}" >&2 # Directs to standard error
  
  ### ... Argument list: needed arguments ----
  cmd_args=(--feature "$feature" --cancer "$cancer")

  ### ... Optional arguments (only added if provided)
  [ -n "$event" ] && cmd_args+=(--event "$event")
  [ -n "$mode" ] && cmd_args+=(--mode "$mode")
  
  echo "Running:"
  echo Rscript 04_001ALLfeatures.R "${cmd_args[@]}"
  
  singularity exec --bind "$PROJECT_DIR" \
  "$SIF_IMAGE" \
  Rscript 004_001allfeatures/04_001ALLfeatures.R \
  "${cmd_args[@]}"
  
done

### ============================================== HOW TO RUN ==========================================================
## DEA events:   muts, met, loss, muts_met, muts_loss, loss_met, muts_met_loss, gain
## PATHS events: KR, crgs, CP, CPcrgs, KRcrgs,
## PATH events:  KEGG,     KEGG_MED,     REACTOME,     PID,     BIOCARTA,     WP
## PATHS events: KEGGcrgs, KEGG_MEDcrgs, REACTOMEcrgs, PIDcrgs, BIOCARTAcrgs, WPcrgs

# DEA:                    sbatch -J "DEA" --export=feature="DEA",event="muts" 004_001allfeatures/s04_001allfeatures.slurm
# dslDEA:                 sbatch -J "dslDEA" --export=feature="dslDEA" 004_001allfeatures/s04_001allfeatures.slurm
# PATHS (default crgs):   sbatch -J "PATHS" --export=feature="PATHS" 004_001allfeatures/s04_001allfeatures.slurm
# PATHS (custom paths):   sbatch -J "PATHS" --export=feature="PATHS",event="crgs" 004_001allfeatures/s04_001allfeatures.slurm
# COEXPR:                 sbatch -J "COEXPR" --export=feature="COEXPR" 004_001allfeatures/s04_001allfeatures.slurm
# dslMUTEX:               sbatch -J "dslMUTEX" --export=feature="dslMUTEX" 004_001allfeatures/s04_001allfeatures.slurm
# MUTEX inputs:           sbatch -J "MUTEX_inputs" --export=feature="MUTEX_inputs" 004_001allfeatures/s04_001allfeatures.slurm
# ATACseq:                sbatch -J "ATACseq" --export=feature="ATACseq" 004_001allfeatures/s04_001allfeatures.slurm
# PATHS_interp:           sbatch -J "PATHS_interp" --export=feature="PATHS_interp" 004_001allfeatures/s04_001allfeatures.slurm
# ENRICH:                 sbatch -J "ENRICH" --export=feature="ENRICH" 004_001allfeatures/s04_001allfeatures.slurm

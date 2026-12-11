#!/usr/bin/env bash

#SBATCH --job-name=submit_corr_models

#SBATCH --output=log/submit_corr_%j.log
#SBATCH --error=err/submit_corr_%j.err

#SBATCH --cpus-per-task=1
#SBATCH --partition=long
#SBATCH --time=1-12:00:00
#SBATCH --mem=1G

echo "Starting CORR launcher..."
echo "Time: $(date '+%Y-%m-%d %H:%M:%S')"

PROJECT_DIR=${PROJECT_DIR:-$(pwd)}

bash "$PROJECT_DIR/004_004models/04_004launch_corr.sh"

echo "Done."

### ... How to run: sbatch 004_004models/slurm/s04_004submit_corr.slurm

#!/usr/bin/env bash

#SBATCH --job-name=submit_epigenomic_models

#SBATCH --output=log/submit_epigenomic_%j.log
#SBATCH --error=err/submit_epigenomic_%j.err

#SBATCH --cpus-per-task=1
#SBATCH --partition=long
#SBATCH --time=20-00:00:00
#SBATCH --mem=1G

echo "Starting EPIGENOMIC launcher..."
echo "Time: $(date '+%Y-%m-%d %H:%M:%S')"

PROJECT_DIR=${PROJECT_DIR:-$(pwd)}

bash "$PROJECT_DIR/004_004models/04_004launch_epigenomic.sh"

echo "Done."

### ... How to run: sbatch 004_004models/slurm/s04_004submit_epigenomic.slurm

#!/usr/bin/env bash

#SBATCH --job-name=submit_full_models

#SBATCH --output=log/submit_full_%j.log
#SBATCH --error=err/submit_full_%j.err

#SBATCH --cpus-per-task=1
#SBATCH --partition=long
#SBATCH --time=12:00:00
#SBATCH --mem=1G

echo "Starting FULL launcher..."
echo "Time: $(date '+%Y-%m-%d %H:%M:%S')"

PROJECT_DIR=${PROJECT_DIR:-$(pwd)}

bash "$PROJECT_DIR/004_004models/04_004launch_full.sh"

echo "Done."

### ... How to run: sbatch 004_004models/slurm/s04_004submit_full.slurm

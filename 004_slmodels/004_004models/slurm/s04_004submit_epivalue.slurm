#!/usr/bin/env bash

#SBATCH --job-name=submit_epivalue_models

#SBATCH --output=log/submit_epivalue_%j.log
#SBATCH --error=err/submit_epivalue_%j.err

#SBATCH --cpus-per-task=1
#SBATCH --partition=long
#SBATCH --time=20-00:00:00
#SBATCH --mem=1G

echo "Starting EPIVALUE launcher..."
echo "Time: $(date '+%Y-%m-%d %H:%M:%S')"

PROJECT_DIR=${PROJECT_DIR:-$(pwd)}

bash "$PROJECT_DIR/004_004models/04_004launch_epivalue.sh"

echo "Done."

### ... How to run: sbatch 004_004models/slurm/s04_004submit_epivalue.slurm

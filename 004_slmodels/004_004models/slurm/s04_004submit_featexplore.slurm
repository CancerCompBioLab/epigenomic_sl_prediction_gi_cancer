#!/usr/bin/env bash

#SBATCH --job-name=submit_featexplore

#SBATCH --output=log/submit_featexplore_%j.log
#SBATCH --error=err/submit_featexplore_%j.err

#SBATCH --cpus-per-task=1
#SBATCH --partition=seoane
#SBATCH --time=7-00:00:00
#SBATCH --mem=1G

echo "Starting FEATEXPLORE launcher..."

PROJECT_DIR=${PROJECT_DIR:-$(pwd)}

bash "$PROJECT_DIR/004_004models/04_004launch_featexplore.sh"

echo "Done."

### ... How to run: sbatch 004_004models/slurm/s04_004submit_featexplore.slurm

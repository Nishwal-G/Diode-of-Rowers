#!/bin/bash
#SBATCH --job-name=rower_diode
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --time=24:00:00
#SBATCH --output=diode-%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source .venv/bin/activate
bash run.sh all --workers "$SLURM_CPUS_PER_TASK"

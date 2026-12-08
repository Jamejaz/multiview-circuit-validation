#!/bin/bash
#SBATCH --job-name=rq5_check
#SBATCH --account=project_XXXXXXX
#SBATCH --partition=small
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:30:00
#SBATCH --output=slurm-%x-%j.out
cd "$SLURM_SUBMIT_DIR/.."
source slurm/env.sh
# --bell runs one 2-qubit circuit with 1,000 shots (a few QPU seconds); remove it to use no QPU time
python -u scripts/00_check_env.py --bell

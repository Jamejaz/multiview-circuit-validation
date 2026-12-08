#!/bin/bash
#SBATCH --job-name=rq5_pilot
#SBATCH --account=project_XXXXXXX
#SBATCH --partition=small
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=03:00:00
#SBATCH --output=slurm-%x-%j.out
cd "$SLURM_SUBMIT_DIR/.."
source slurm/env.sh
/appl/local/quantum/resource-checker/project-qpu-allocations $PROJECT || true
# 23 circuits: qft_n4 repeated 8 times, 10 of its mutants, 5 controls (one per pair type)
python -u scripts/01_build_session.py --session PILOT --refs qft_n4 --max-mutants 10 --controls first
python -u scripts/02_run_session.py --session PILOT --shots 4000
python -u scripts/03_analyze.py --session PILOT
/appl/local/quantum/resource-checker/project-qpu-allocations $PROJECT || true

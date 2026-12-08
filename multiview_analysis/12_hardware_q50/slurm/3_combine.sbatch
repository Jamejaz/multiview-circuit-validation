#!/bin/bash
# After S1 and S2 are both finished:  sbatch 3_combine.sbatch   (no QPU time)
#SBATCH --job-name=rq5_combine
#SBATCH --account=project_XXXXXXX
#SBATCH --partition=small
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=00:30:00
#SBATCH --output=slurm-%x-%j.out
cd "$SLURM_SUBMIT_DIR/.."
source slurm/env.sh
python -u scripts/03_analyze.py --session S1
python -u scripts/03_analyze.py --session S2
python -u scripts/04_combine.py --sessions S1,S2

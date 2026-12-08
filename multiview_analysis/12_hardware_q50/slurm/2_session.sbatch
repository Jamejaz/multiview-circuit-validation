#!/bin/bash
# Full session: 26 references x 8 repeats + 905 mutants + 390 controls = 1,503 circuits.
# Submit twice on different days/calibrations:  sbatch --export=ALL,SESSION=S1 2_session.sbatch
#                                                sbatch --export=ALL,SESSION=S2 2_session.sbatch
# The run is resumable: if the Slurm job ends early, submit again with the same SESSION.
#SBATCH --job-name=rq5_session
#SBATCH --account=project_XXXXXXX
#SBATCH --partition=small
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=24:00:00
#SBATCH --output=slurm-%x-%j.out
cd "$SLURM_SUBMIT_DIR/.."
source slurm/env.sh
SESSION=${SESSION:-S1}
SHOTS=${SHOTS:-4000}
/appl/local/quantum/resource-checker/project-qpu-allocations $PROJECT || true
# builds only the references that are missing; stops here if the build fails
python -u scripts/01_build_session.py --session $SESSION || exit 1
python -u scripts/02_run_session.py --session $SESSION --shots $SHOTS
python -u scripts/03_analyze.py --session $SESSION
/appl/local/quantum/resource-checker/project-qpu-allocations $PROJECT || true

# Common environment for all steps. Edit PROJECT once.
export PROJECT="project_XXXXXXX"          # LUMI project with a Q50 QPU allocation
module use /appl/local/quantum/modulefiles
# Module name differs between CSC examples; load whichever exists.
module load fiqci-vtt-qiskit 2>/dev/null || module load fiqci-qiskit
export DEVICES=("q50")
source $RUN_SETUP

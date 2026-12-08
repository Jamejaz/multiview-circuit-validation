# Step 12: hardware experiment on VTT Q50 (RQ5)

Runs reference circuits, single-change mutants and cancelling-pair controls on the 53-qubit VTT Q50 device (accessed through LUMI) and tests whether each modified circuit is distinguishable from repeated runs of its reference. Paper: Sections 5.6, 6.5 and 7.5, Table 17, Figure 8.

## Contents

| Path | Content |
|---|---|
| `ANALYSIS_PLAN.md` | selection rules, decision rule and outcomes, written before sessions S1 and S2 |
| `data/manifest.csv` | the 1,321 circuits: 26 references, 905 mutants, 390 controls, with their exact-output labels |
| `data/circuits/` | the circuits as OpenQASM 2 (original gates, no transpilation) |
| `data/selection_summary.json` | counts of the selection steps |
| `scripts/` | Python scripts, run in the order below |
| `slurm/` | LUMI batch scripts (`env.sh` holds the project number and the module setup) |
| `results/PILOT`, `results/S1`, `results/S2` | per session: executed native circuits (`.qpy`), raw counts (`raw/`), build and run logs, `per_circuit.csv`, `summary.json`, `report.md` |
| `results/combined_S1_S2.*` | decisions of both sessions combined ("detected in both sessions") |
| `results/simulated_sessions.csv` | noiseless counterpart with the same procedure |
| `results/S1/native_scores.csv` | the six pre-execution measures on the executed native circuits |
| `results/table_hardware.tex`, `results/fig_hardware.*` | Table 17 and Figure 8 |

## Decision rule

For each circuit, the Jensen-Shannon distance between its counts and the pooled counts of the 8 reference runs of the same session is compared with a threshold tau, the larger of (a) the 99% quantile of the simulated finite-shot null and (b) the largest leave-one-out distance among the 8 reference runs. A circuit is detected in a session if its distance exceeds tau; the primary outcome is detection in both sessions. Details: `ANALYSIS_PLAN.md`.

## Re-running

Analysis only, from the stored counts (no QPU access, a few minutes):

```
python scripts/03_analyze.py --session S1
python scripts/03_analyze.py --session S2
python scripts/04_combine.py --sessions S1,S2
python scripts/05_figure.py
python scripts/06_native_scores.py          # needs the repository root (default: two levels up)
python scripts/07_simulated_sessions.py
```

Full hardware run (needs a LUMI project with a Q50 allocation; about 2,500 QPU seconds per session):

```
python scripts/prepare_circuits.py          # optional: rebuilds data/ from the repository
cd slurm                                    # set PROJECT in env.sh first
sbatch 0_check_env.sbatch
sbatch 1_pilot.sbatch
sbatch --export=ALL,SESSION=S1 2_session.sbatch
sbatch --export=ALL,SESSION=S2 2_session.sbatch     # on another day / calibration
sbatch 3_combine.sbatch
```

`status.sh` prints the progress of a running session. Runs are resumable: submitting the same session again keeps the completed jobs.

## Provenance

Each session log (`results/*/run_log.jsonl`, step `provenance`) records the SHA-256 of `data/manifest.csv` and of the run scripts (`00`-`04`, `q50_common.py`). The files in this folder have the same hashes as those used for S1 and S2. Each log also records the calibration set and the job identifiers. Qiskit 2.1.2 and iqm-client 36 were used on LUMI; the analysis scripts also run with the versions in `requirements.txt`.

The two sessions ran on 2 and 3 December 2026 with different calibration sets.

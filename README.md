# Multi-View Validation of Quantum Circuits: replication package

Replication package for the paper **"Multi-View Validation of Quantum Circuits Under Controlled Mutations: Structural, Interaction, and Behavioral Blind Spots"** (ACM Transactions on Software Engineering and Methodology).

The study asks whether pre-execution comparisons of a quantum circuit detect the same modifications as its output distribution. Six pre-execution measures and one behavioral measure are applied to the same pairs of reference circuit and mutant:

| Measure | Compares | Name in the code |
|---|---|---|
| SIS (Structural Integrity Score) | gate count, depth, CX count, DAG properties | `SIS` |
| CISS (Circuit Interaction and Semantic Similarity Score) | operations, their order, dependencies, qubit interactions | `IGS`, `IGS_main`, `IGS-L` |
| OIS (Operational Integrity Score) | output distributions (1 - Jensen-Shannon distance) | `OIS`; exact: `B_ideal`; 1,024 shots: `B_sampled` |
| GSS (Global Structural Similarity) | gate count, depth, CX count | `GSD_baseline` |
| EJS (Edge-Jaccard Similarity) | sets of coupled qubit pairs | `EJS_baseline` |
| GES (Gate-Sequence Edit Similarity) | Levenshtein distance of gate sequences | `GES_baseline` |
| GED (approximate graph-edit similarity) | bipartite graph matching of the CISS graphs | `GED` |

- **Definitions:** every criterion used in the paper (effective mutant, behavior-changing, controls, matched control flag rate, canonicalization, equivalence labels, and others) is defined in [`docs/DEFINITIONS.md`](docs/DEFINITIONS.md).
- **Where each result comes from:** [`docs/PAPER_MAP.md`](docs/PAPER_MAP.md) maps every table, figure and section of the paper to its script and result file.
- **Numbers:** every number of the primary experiment is in [`multiview_analysis/09_results/results_ledger.tsv`](multiview_analysis/09_results/results_ledger.tsv); every number of the additional checks (step 11) is recomputed by [`multiview_analysis/11_revision_checks/verify_revision_numbers.py`](multiview_analysis/11_revision_checks/verify_revision_numbers.py).

## Package contents at a glance

| Part | Question | Folder |
|---|---|---|
| Primary experiment | SIS, CISS and OIS on 3,192 mutants of 133 QASMBench circuits | `study_code/`, `study_results/` |
| Multi-view analysis | Exact behavior, controls, matched operating points, baselines, Muskit | `multiview_analysis/01_...` to `10_...` |
| Muskit oracle on the unmodified programs | Do the released Muskit oracle outcomes also fail the original programs? | `multiview_analysis/11_revision_checks/muskit_original_oracle/` |
| Canonicalized comparison | Do the behavior-preserving controls survive when both circuits are normalized first? | `.../canonicalization/`, `.../canonicalization_compiler/` |
| Single-change corpus | Do the results hold for mutants that make exactly one change? | `.../first_order/` |
| Equivalence-checking labels (MQT QCEC) | Do the results hold for every computational-basis input, and for circuits above the simulation limit? | `.../qcec/` |
| Shot-noise check on effective mutants | Section 6.3.9 without the 16 non-effective mutants | `.../shot_noise_effective/` |
| Exact-engine correction | A measurement-deferral rule corrected; no circuit of the study is affected | `.../exact_engine_fix/` |
| Hardware experiment (RQ5) | Do the blind spots occur on the 53-qubit VTT Q50 device? | [`multiview_analysis/12_hardware_q50/`](multiview_analysis/12_hardware_q50/README.md) |

## Repository layout

```
README.md, CHANGELOG.md, LICENSE, CITATION.cff
docs/DEFINITIONS.md           criteria and definitions used in the paper
docs/PAPER_MAP.md             paper table / figure / section -> script and result file
requirements.txt              pinned Python environment (Python 3.11, Qiskit 2.3.1; QCEC for step 11)
data/QASMBench/               the 133 reference circuits (small, medium, large)
study_code/                   code of the primary experiment (12 scripts, see below)
study_results/                result files produced by study_code (17 files)
multiview_analysis/           multi-view analysis: scripts and outputs, one folder per step (01-12)
run_all.sh                    re-runs every multiview_analysis step in order
repo_paths.py                 repository-relative paths used by the multiview_analysis scripts
external/fetch_external.sh    fetches the Muskit repository (needed for steps 08 and 11)
paper/                        figures and LaTeX tables used in the paper
```

## Primary experiment (`study_code/`, `study_results/`)

These are the scripts of the original experiment and the result files they produced. Their code is unchanged except for two edits: hard-coded local folder paths are replaced by repository-relative paths (`data/QASMBench`, `results`, `external/muskit`), and the files are renamed as below, with matching changes to the import lines and usage comments that name them. Module docstrings and comments are shortened; the code is unchanged (checked by comparing the syntax trees). Running a script writes its outputs to `results/`; the stored copies of those outputs are in `study_results/`.

| File | Original file name | Purpose |
|---|---|---|
| `metric_pipeline.py` | `main_metric_Github.py` | SIS, CISS (IGS-L) and OIS implementation |
| `mutation_pipeline.py` | `rem_style_validation_pipline_v2.py` | mutation generator (seed 42), metric corpus, baselines GSS, EJS and GES |
| `seed_robustness.py` | `rem_validation_multiseed.py` | mutation-seed robustness |
| `ged_baseline.py` | `add_ged_baseline.py` | approximate graph-edit baseline |
| `ged_table_and_figure.py` | `finalize_ged_table_and_figure.py` | GED table and figure |
| `roc_and_threshold_results.py` | `finalize_result.py` | ROC and threshold results |
| `bootstrap_and_mcnemar.py` | `mcnemar_bootstrap_ci.py` | bootstrap intervals and McNemar test |
| `staged_screening.py` | `staged_pipeline_analysis.py` | staged screening rule |
| `analyze_internal_corpus.py` | `analyze_internal_full_metric_corpus.py` | descriptive analysis of the metric corpus |
| `semantics_preserving_controls.py` | `run_semantics_preserving_controls.py` | semantics-preserving controls |
| `muskit_metric_comparison.py` | `run_muskit_metric_comparison.py` | metrics on the Muskit mutants |
| `analyze_muskit_results.py` | `analyze_muskit_final_results.py` | Muskit result analysis |

In three result files (`muskit_analysis_ready_corrected.csv`, `muskit_exclusions.csv`, `seed_study_seed_robustness_settings.json`) the stored local file paths are replaced by repository-relative paths. All values are unchanged.

## Multi-view analysis (`multiview_analysis/`)

It reads `study_results/`, re-runs the generator in `study_code/` without modifying it, and adds exact output distributions, frozen populations, behavior-preserving controls, matched operating points, circuit-level resampling, finite-shot analysis, the Muskit re-analysis, the additional checks of step 11 and the hardware experiment. Each script's header states its inputs, decision rules and random seeds.

| Step | Folder | Main scripts | Paper |
|---|---|---|---|
| 01 | `01_mutant_regeneration/` | `regenerate_primary_mutants.py`, `replay_semantics_controls.py` | Sec. 5.2, 5.3 |
| 02 | `02_populations/` | `freeze_populations.py` | Sec. 5.2, 5.3 |
| 03 | `03_exact_behavior/` | `exact_engine.py`, `validate_exact_engine.py`, `compute_exact_distributions.py`, `analyze_exact_vs_sampled.py`, `analyze_finite_shots.py` | Sec. 5.3, 6.3.9 |
| 04 | `04_cross_view/` | `compute_components.py`, `analyze_cross_view.py`, `capability_map_definitional.py` | Sec. 6.1, 6.2 |
| 05 | `05_matched_operating_points/` | `analyze_matched_operating_points.py` | Sec. 6.3.2 |
| 06 | `06_circuit_level_uncertainty/` | `analyze_circuit_level_uncertainty.py` | Sec. 6.3.3 |
| 07 | `07_robustness_and_baselines/` | `compute_ged_baseline.py`, `analyze_robustness.py` | Sec. 6.3.5 to 6.3.8 |
| 08 | `08_muskit_external/` | `discover_encoding.py`, `muskit_exact.py`, `analyze_muskit.py`, `analyze_muskit_ranking.py` | Sec. 5.4, 6.4 |
| 10 | `10_compiler_controls/` | `verify_reproduction.py`, `freeze_manifests.py`, `run_compiler_controls.py`, `pilot_gates.py`, `analyze_compiler_controls.py`, `make_outputs.py` | Sec. 5.3, 6.2.3, 6.3.2, 6.3.8 |
| 11 | `11_revision_checks/` | see its [`README.md`](multiview_analysis/11_revision_checks/README.md) | Sec. 6.3.8, 6.3.9, 6.4.3, 8 |
| 12 | `12_hardware_q50/` | see its [`README.md`](multiview_analysis/12_hardware_q50/README.md) | Sec. 5.6, 6.5, 7.5 |
| 09 | `09_results/` | `build_ledger.py`, `manuscript_tables.py`, `latex_tables.py`, `manuscript_figures.py`, `build_manifest.py` | all tables and figures |

### Populations

Frozen in `multiview_analysis/02_populations/` with SHA-256 fingerprints, except the single-change corpus and the hardware set, which are listed with their result files.

| ID | Population | Size |
|---|---|---:|
| P1 | generated mutants (133 references x 8 operators x 3 severities) | 3,192 |
| P2 | effective mutants (P1 without the 48 mutants identical to their reference) | 3,144 |
| P3 | effective mutants with at most 14 qubits (exact behavior available) | 2,028 |
| P4 | cancelling-pair controls (inserted pairs of cancelling gates) | 1,140 |
| P5 | evaluated Muskit mutants | 1,496 |
| C  | compiler-derived controls (76 references, 4 configurations, seeds 0 and 17) | 608 cross-stage, 304 stage-aligned |
| F  | single-change mutants (86 references) | 3,233 generated, 3,214 effective |
| H  | hardware set (26 references, 2 to 6 qubits): single-change mutants and cancelling-pair controls | 905 mutants, 390 controls |

## Environment

```bash
python3.11 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

Use Qiskit 2.x. The data were produced with Qiskit 2.3.1. Under Qiskit 1.x, OpenQASM 2 `if` statements do not load as `IfElseOp`, and some mutants do not regenerate.

## Reproducing the results

```bash
bash external/fetch_external.sh     # needed for steps 08 and 11 (Muskit)
bash run_all.sh                     # runs all steps in order
```

Step 12 needs a LUMI project with access to VTT Q50 for new hardware runs; `run_all.sh` re-runs only its analysis from the stored counts. The full pipeline takes several hours on a laptop. The longest parts are mutant regeneration (about 1 hour), the GED baseline (1 to 2 hours), the compiler-derived controls (about 6 hours on 2 cores) and, in step 11, the canonicalized comparison and the QCEC labels (about 1 to 2 hours each on 2 cores). Steps 04 to 09 read the stored outputs of the earlier steps and run in minutes, so they can be re-run on their own. Fixed seeds:

| Step | Seed |
|---|---|
| Mutation stream | 42 |
| Calibration splits (steps 05 and 11) | 20260928 |
| Bootstrap (step 06) | 20260929 and 20260930 |
| Shot resampling (step 03) | 20261001 |
| Compiler-control calibration splits and bootstrap (step 10) | 42 and 20261009; transpiler seeds 0 and 17 |
| Single-change locations, compiler-mutant sample, other-input check (step 11) | `random.Random(f"{reference}|{operator}|20261027")`, 20261027 |
| QCEC validation circuits (step 11) | 1 |
| Hardware: session build, job order, analysis bootstrap, noiseless counterpart (step 12) | 2026, 7, 11, 2026 |

## Built-in checks

- **Mutant regeneration.** All 3,192 mutants are regenerated with the original generator and reproduce the nine stored deterministic scores exactly.
- **Control replay.** All 1,140 cancelling-pair controls are replayed and verified.
- **Exact-distribution engine.** Validated against Qiskit statevector simulation, against high-shot Aer sampling for circuits with mid-circuit measurement, reset and classical control, for normalization, for determinism, and for equivalence of its breadth-first and depth-first modes (`multiview_analysis/03_exact_behavior/validation/`).
- **Frozen populations.** Population files carry SHA-256 fingerprints and pass 23 invariant checks.
- **Additional checks (step 11).** The scoring path used in step 11 reproduces the stored scores of the primary corpus exactly; canonicalization leaves every exact output unchanged; the QCEC labels are validated against exact all-input distributions on 300 random circuits.
- **Hardware (step 12).** The run scripts and the circuit manifest of step 12 have the SHA-256 recorded in the session logs; the analysis scripts reproduce the stored combined results exactly.
- **Artifact manifest.** `multiview_analysis/09_results/artifact_manifest.tsv` lists the SHA-256 of every analysis file.

## Known issues in the original data

[`multiview_analysis/09_results/issue_register.md`](multiview_analysis/09_results/issue_register.md) lists the issues found in the code and stored data of the primary experiment and in the released Muskit data, how the analysis handles each one, and further issues examined in step 11.

## External data

- **QASMBench** (Li et al., ACM Transactions on Quantum Computing, 2023): reference circuits in `data/QASMBench/`, distributed under the QASMBench license (https://github.com/pnnl/QASMBench).
- **Muskit** (Mendiluze et al., ASE 2021): fetched at commit `5e697b4` by `external/fetch_external.sh`; not redistributed.

## License

MIT (see `LICENSE`). Third-party data keep their own licenses.

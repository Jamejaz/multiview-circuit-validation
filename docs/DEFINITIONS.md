# Definitions and criteria

Every criterion used in the paper, with the code that implements it. Paths are relative to `multiview_analysis/` unless they start with `study_code/`.

## Circuits and mutants

| Term | Definition | Implementation |
|---|---|---|
| Reference circuit | One of the 133 QASMBench circuits with at most 40 qubits and 2,000 instructions | `study_code/mutation_pipeline.py` (`load_filtered_circuits`) |
| Mutation operator | One of eight operators: single- and two-qubit gate deletion, gate insertion, gate substitution, gate reordering, Trojan-NOT, Trojan-H, qubit swap | `study_code/mutation_pipeline.py` (`inject_severity`) |
| Severity | s in {0.1, 0.3, 0.6}; the number of changes is a share of the eligible or total instructions, with a cap of floor(n/2) (paper Table 3, Eq. 12) | same |
| Effective mutant | A generated mutant whose instruction list differs from its reference (48 of 3,192 are identical or differ only in the order of commuting operations) | `02_populations/scripts/freeze_populations.py` |
| OIS-compatible | The reference has at most 14 qubits, so its exact output distribution can be computed (86 references, 2,028 effective mutants) | same |
| Single-change mutant | One operator applied exactly once, at five locations per operator and reference (fewer when fewer exist), same eligibility and substitution map as the study | `11_revision_checks/first_order/scripts/run_first_order.py` |

## Behavior

| Term | Definition | Implementation |
|---|---|---|
| Observable | The joint distribution over all classical registers of the circuit after `measure_all` is appended, for the all-zero input, under ideal (noiseless) execution | `03_exact_behavior/exact_engine.py` |
| OIS | 1 - Jensen-Shannon distance (base 2) between the two output distributions | `03_exact_behavior/exact_engine.py` (`jsd_base2`) |
| OIS_ideal | OIS on exact distributions | `03_exact_behavior/scripts/compute_exact_distributions.py` |
| OIS_1024 | OIS on the stored 1,024-shot distributions of the primary run (no simulator or transpiler seed recorded, so not exactly reproducible) | `study_results/full_metric_corpus.csv` |
| Behavior-changing | OIS_ideal < 0.95 | `04_cross_view/scripts/analyze_cross_view.py` |
| Unchanged output | Exact output distribution identical to that of the reference; 2 of the 2,028 mutants differ but keep OIS_ideal >= 0.95 and count as not behavior-changing | `04_cross_view/cross_view_P3.csv` (`ideal_identical`) |
| Equivalence label | MQT QCEC check for every computational-basis input: `equivalent`, `not_equivalent`, `undecided` (no result within 10 s) or `unsupported` (classical control). Measurements are deferred to ancillas when they are not terminal. Sound for `equivalent`; `not_equivalent` can also mean a phase-only difference that no measurement detects | `11_revision_checks/qcec/scripts/run_qcec.py` |

## Pre-execution decisions

| Term | Definition | Implementation |
|---|---|---|
| Flag | score < tau; primary tau = 0.95, also 0.90 and 0.99 | all analysis steps |
| Behavioral coverage | Share of behavior-changing mutants flagged by a pre-execution measure | `04_cross_view/` |
| Structural blind spot | Effective mutant with SIS >= tau; blind-spot recovery is the share of these flagged by another measure | `04_cross_view/` |
| Representation capability | Per measure and operator: invariant (the score is 1 for every effective mutant), partial (at least one term cannot change) or capable | `04_cross_view/scripts/capability_map_definitional.py` |

## Behavior-preserving controls

| Term | Definition | Implementation |
|---|---|---|
| Cancelling-pair control | A pair X·X, H·H, S·S†, CX·CX or SWAP·SWAP inserted three times at random positions into each of the 76 references whose operations are unitary apart from measurements and barriers (1,140 controls); scored "raw-aligned", i.e. inserted in the complete reference circuit | `01_mutant_regeneration/scripts/replay_semantics_controls.py` |
| Compiler-derived control | Compilation of a reference with one of four Qiskit configurations (optimization level 1 or 3, basis translation, line routing), transpiler seeds 0 and 17. Cross-stage: C vs T(C). Stage-aligned: T_0(C) vs T_17(C). Compilations that change the exact output by TVD > 1e-8 are excluded | `10_compiler_controls/scripts/run_compiler_controls.py` |
| Control flag rate | Share of controls flagged at a threshold | steps 04, 05, 10 |
| Matched operating point | Threshold set so that a measure flags a target share (1, 5, 10, 20%) of the controls. Tables 10 and 14: threshold on all controls of the 86 references. Table 11: median over 500 algorithm-level 50/50 calibration splits on the 76 references with controls (seed 20260928) | `05_matched_operating_points/`, `10_compiler_controls/scripts/analyze_compiler_controls.py` |
| Algorithm | A reference and its transpiled version; 86 references = 44 algorithms, 76 references with controls = 39 algorithms | step 05 |
| Canonicalization | Applied to both circuits: barrier removal and cancellation of adjacent inverse gates (X, Y, Z, H, CX, CY, CZ, SWAP, CCX, S·S†, T·T†, √X·√X†) to a fixed point, then merging of consecutive single-qubit gates into one U gate, then cancellation again. Exact outputs are checked to be unchanged | `11_revision_checks/canonicalization/scripts/run_canonicalization.py` |

## External evaluation (Muskit)

| Term | Definition | Implementation |
|---|---|---|
| Specification construct | Exact output of each mutant compared with the program specification, reading inputs and outputs from the qubits that reproduce the specification for the unmodified program | `08_muskit_external/scripts/discover_encoding.py`, `muskit_exact.py` |
| OIS_ext | OIS computed from the released 100-shot result summaries against the specification | `08_muskit_external/` |
| Released oracle outcome | Muskit's wrong-output and output-probability verdicts in `testResults.txt`, restricted to specified inputs | `study_code/analyze_muskit_results.py` |
| Release configuration | The cleaning configuration (input as full-register integer; measured qubits per program) that reproduces the released `cleanResults.txt` exactly | `11_revision_checks/muskit_original_oracle/scripts/infer_release_configuration.py` |

## Hardware experiment

| Term | Definition | Implementation |
|---|---|---|
| Hardware set | 26 references (2 to 6 qubits, at most 60 CZ gates after mapping), their 905 effective single-change mutants and their 390 cancelling-pair controls | `12_hardware_q50/scripts/prepare_circuits.py` |
| Ideal output changed / unchanged | Exact output distribution of the circuit differs from / equals that of its reference | `12_hardware_q50/data/manifest.csv` |
| Session | One run of all circuits on one calibration set: 8 runs of each reference, 4,000 shots per circuit, optimization level 0, one fixed qubit layout per reference | `12_hardware_q50/scripts/02_run_session.py` |
| Threshold tau | Per reference and session, the larger of the 99% quantile of the finite-shot null and the largest leave-one-out Jensen-Shannon distance among the 8 reference runs | `12_hardware_q50/scripts/03_analyze.py` |
| Detected | Jensen-Shannon distance between the circuit's counts and the pooled reference runs exceeds tau | same |
| Detected in both sessions | Detected in S1 and in S2; the primary outcome | `12_hardware_q50/scripts/04_combine.py` |
| Change in native CZ count | Absolute difference in CZ gates between the executed native circuit and the executed native reference | `12_hardware_q50/scripts/03_analyze.py` |
| Noiseless counterpart | The same circuits, shots, reference runs and decision rule, with counts drawn from the exact output distributions | `12_hardware_q50/scripts/07_simulated_sessions.py` |

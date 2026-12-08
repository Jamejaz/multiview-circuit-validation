# Compiler-derived controls: GO/HOLD report

**Decision: GO.** The extension is reported within RQ2 and RQ3 of the paper. The cross-stage results rest on all 39 algorithms. The stage-aligned results rest only on routing, with 54 controls from 28 algorithms, and should be presented with that limit stated. All feasibility gates passed.

## 1. Execution authority

- **Code and data:** this repository, run unchanged.
  - The mutant generator and the six pre-execution measures are in `study_code/mutation_pipeline.py` and `study_code/ged_baseline.py`.
  - The exact engine is `multiview_analysis/03_exact_behavior/exact_engine.py`.
  - The references are the QASMBench files in `data/QASMBench`.
  - The mutants are the regenerated, fingerprint-verified files in `01_mutant_regeneration/regenerated/qasm`.
- **Environment:** Python 3.11.17, Qiskit 2.3.1, NumPy 1.26.4, SciPy 1.17.1 and pandas 2.2.2 (`requirements.txt`), on Linux with 2 cores. Hashes are in `full/run_metadata*.json`.
- **Protocol:** the frozen protocol and pilot runner are in `protocol/`, and their 7 unit tests pass.
  - The runner keeps the protocol's case types, compiler configurations, seeds, tolerance and calibration rule.
  - Its own measurement oracle and its metric adapter template were replaced by bridges to the study's code.

## 2. Gate 0: reproduction (PASS)

The bridge was checked on 30 pairs chosen by the hash of `mutant_id`, with no scores used in the selection.

- All six scores reproduce at a tolerance of 5e-7.
- The exact OIS (B_ideal) reproduces at 1e-8.

On the first attempt, CISS reproduced 28/30 and GED 25/30. The cause is a defect already present in the original code, now **ISS-8**:

- The unitary-fingerprint cache uses (name, params) as its key and ignores gate width.
- As a result, the fingerprint used for every `barrier` depends on the first barrier a process meets.
- Stored values reproduce exactly once the cache is warmed in corpus order, which is the order in which the original processes walked the corpus.

The metric code is not modified. See `README.md`.

## 3. Pilot (GO)

The pilot used 10 references, chosen by a systematic sample over (qubits, gate count) of the 39 algorithms, with 2 mutants each chosen by hash. It produced 452 cases.

| Gate | Result |
|---|---|
| Valid controls in at least 2 configurations | 10/10 |
| Controls that change the representation (non-trivial) | 10/10 |
| Retained controls that violate the output | 0 |
| Exclusions | 4 compiled mutants at optimization level 3, with TV ~1e-5 |
| Cross-stage comparison feasible | Yes |
| Stage-aligned comparison feasible | Only under routing (7/40 seed pairs differ in the pilot) |

## 4. Full study

The full study covered 76 references (39 algorithms) and 1,797 mutants, of which 1,659 change behavior. It produced 31,205 scored cases and no scoring errors.

**Controls.**

- All 608 compiled references preserve the exact output (maximum TV 2.4e-9).
- 493 of them change the operation list.
- Basis translation returns 68 of its 152 controls unchanged.
- Seeds 0 and 17 give identical circuits for both optimization levels and for basis translation. Under routing, 54 of 76 seed pairs differ.

**Exclusions.** 128 compiled mutants (64 mutants, 24 references), all at optimization level 3, changed the exact output by a TV between 1.9e-8 and 2.6e-5. They are logged in `full/errors.json`. No compiled reference was excluded.

**Continuity.** Re-scoring the uncompiled pairs of the same 76 references gives coverage at 0.95 of SIS 73.1% and CISS 94.7%; the paper reports 72.8% and 94.1% on 86 references. The cancelling-pair matched analysis on these 76 references reproduces the paper's pattern at 10%: GED 73.1%, GES 62.7%, SIS 31.7%, CISS 29.3% (the paper reports 72.4, 62.7, 31.4 and 30.2).

### Main results

**Behavior-preserving controls flagged at the 0.95 threshold.**

| Controls | SIS | CISS | GSS | EJS | GES | GED |
|---|---|---|---|---|---|---|
| Cancelling pairs (paper) | 46.6 | 98.3 | 45.4 | 16.1 | 47.4 | 29.7 |
| Compiler-derived, cross-stage (608) | 70.7 | 77.6 | 70.7 | 17.4 | 78.5 | 72.0 |
| Routing seed pairs that differ (54) | 11.1 | 96.3 | 11.1 | 3.7 | 72.2 | 92.6 |

**AUC: behavior-changing mutants versus controls** (95% interval from resampling algorithms).

| Comparison | SIS | CISS | GSS | EJS | GES | GED |
|---|---|---|---|---|---|---|
| Cancelling pairs, 76 references | 0.647 | 0.673 | 0.637 | 0.484 | **0.895** | **0.887** |
| Cross-stage | 0.603 | 0.608 | 0.605 | 0.551 | 0.599 | 0.637 [0.621, 0.654] |
| Stage-aligned (routing) | **0.897** [0.823, 0.953] | 0.658 | **0.889** | 0.511 | 0.638 | 0.370 [0.264, 0.482] |

**Sensitivity at a 10% target control flag rate** (median over 500 splits, with the achieved control flag rate in parentheses).

| Comparison | SIS | CISS | GSS | EJS | GES | GED |
|---|---|---|---|---|---|---|
| Cancelling pairs | 31.7 (10.0) | 29.3 (10.0) | 26.9 (10.0) | 11.5 (9.1) | 62.7 (10.0) | 73.1 (10.0) |
| Cross-stage | 0.0 (0.0)* | 12.2 (10.3) | 0.0 (0.0)* | 14.0 (10.3) | 12.0 (10.0) | 11.5 (9.9) |
| Stage-aligned (routing) | 76.0 (12.9) | 23.3 (9.5) | 73.2 (13.3) | 6.0 (0.0) | 34.6 (10.7) | 6.1 (10.7) |

\* SIS and GSS score exactly 0 on 10.7% and 10.4% of the compiler-derived controls. No threshold therefore flags 10% of the controls, and the strict cutoff flags none of them. The mean over splits is 6.7% sensitivity at a 5.4% achieved rate.

**Per operator.** In the cross-stage comparison at the 10% target (mean over splits), the measures detect 4-30% of each operator. Qubit swap is the highest for every measure (17-30%); the other operators range from 4% to 22%.

**Cost.** Median compile time per circuit is 2.5-8.5 ms. Median scoring time per pair, which rises with compiled size, is:

- GED: 3.2-18.6 ms;
- GES: 1.8-13.0 ms;
- CISS: 1.6-4.1 ms;
- SIS: below 1.3 ms.

### Analysis choices made after the first full analysis (documented, no metric tuning)

- In the first analysis, the pooled stage-aligned row compared routing-only controls with mutants from all four transformations. That is not a like-for-like comparison. The stage-aligned analysis is now restricted to the transformations that produce differing seed pairs, which is routing only.
- Matched sensitivities are reported as medians over splits, the statistic used in the paper's Table 9. Means are kept in `calibrated_operating_points.csv`.
- Neither change touches a threshold, a weight or a measure.

## 5. How the evidence changes the interpretation

1. **The main finding holds.** Pre-execution differences do not indicate behavioral change. Across a compilation step, every measure flags most behavior-preserving compilations, and none separates behavior-changing mutants from them well (AUC 0.55-0.64).
2. **The advantage of the edit-distance baselines holds only with the cancelling-pair controls.**
   - In the cross-stage comparison, GES and GED are no better than SIS or CISS.
   - In the stage-aligned comparison under routing, the order reverses. SIS and GSS separate best, and GED scores most benign seed pairs as more different than behavior-changing mutants (AUC below 0.5).
   - The protocol's hypothesis, that the GES/GED advantage depends on matching representations, is only partly supported. Matching the compilation stage does not bring the advantage back, at least for routing-seed controls.
   - A plausible mechanism, not tested here, is that changing the routing seed moves SWAP-derived CX gates and qubit labels across the whole circuit. That alters labeled graphs and gate sequences widely, but barely changes aggregate counts.
3. **This is a measured result, not a general one.** It covers one SDK, four configurations, two seeds, the all-zero input and the study's output observation. The stage-aligned evidence rests on a small control set (54 controls, 28 algorithms), so its achieved flag rates differ from the target.

## 6. Deliverables

- Per-case results: `full/cases.csv`.
- Manifests and file hashes: `manifests/`.
- Exclusion log: `full/errors.json`.
- Pinned scripts: `scripts/`.
- Environment and hashes: `run_metadata*.json`.
- Tables and figure: `manuscript/tables`, `manuscript/fig_compiler_matched.pdf`.
- Numbers: `manuscript/numbers_compiler_controls.json`, plus rows `CMP-*` in `09_results/results_ledger.tsv`.
- This report.

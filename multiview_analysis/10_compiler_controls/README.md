# Step 10: compiler-derived controls

Extension of RQ2/RQ3. It asks whether the cross-view results hold when behavior-preserving changes come from ordinary Qiskit compilation instead of inserted cancelling gate pairs. No new research question, measure or weighting is introduced.

## Design (fixed before scoring; see `protocol/protocol.json`)

- **References:** the 76 references that have semantics-preserving controls (39 algorithms). **Mutants:** all 1,797 of their effective, regenerated P3 mutants.
- **Compilations:** four configurations, each run with transpiler seeds 0 and 17:
  - optimization level 1;
  - optimization level 3;
  - basis translation to {rz, sx, x, cx} at level 0;
  - routing on a bidirectional line, using SABRE layout and routing at level 1.
- **Comparisons:**
  - `compiler_benign_cross_stage`: C vs T(C);
  - `compiled_mutant_cross_stage`: C vs T(M);
  - `compiled_mutant_stage_aligned`: T_s(C) vs T_s(M);
  - `compiler_benign_stage_aligned`: T_0(C) vs T_17(C);
  - `original_mutant`: C vs M, uncompiled, scored again for continuity.
- **Behavior:** computed by the study's exact engine on the study's observable, which is the joint distribution over all classical registers plus the final readout. The readout of each logical qubit is taken from the physical qubit that holds it at the end of compilation (`final_index_layout`). A compiled circuit whose exact output differs from its source by a total variation distance above 1e-8 is excluded and logged in `full/errors.json`.
- **Scores:** SIS, CISS, GSS, EJS, GES and GED come from the study code, executed unchanged through `scripts/paper_bridge.py`.
- **Analysis:**
  - the original threshold of 0.95;
  - AUC with resampling at the algorithm level;
  - matched operating points at 5% and 10% control flag rates, over 500 splits of algorithms into two halves (the rule of the protocol and of Step 05). The achieved control flag rate is reported alongside each result.
  - Seed pairs that produce identical circuits are counted but not used to set thresholds.

## Order of execution

| Script | Purpose | Output |
|---|---|---|
| `scripts/verify_reproduction.py` | Gate 0: the bridge reproduces 30 stored pairs (all six scores at 5e-7, exact OIS at 1e-8) | `gate0_reproduction/` |
| `scripts/freeze_manifests.py` | Freezes the pilot and full manifests from metadata only, and records file hashes | `manifests/` |
| `scripts/run_compiler_controls.py` | Compiles, computes exact behavior and scores each case (one CSV per reference, resumable) | `pilot/`, `full/` |
| `scripts/pilot_gates.py` | Checks the frozen pilot gates (result: GO) | `pilot/pilot_gates.json` |
| `scripts/analyze_compiler_controls.py` | Analysis | `full/analysis/` |
| `scripts/make_outputs.py` | Tables, figure and number file | `manuscript/` |

Runtime: about 5.7 hours on 2 cores for the full set (31,205 scored cases). The biggest costs are GED and GES on the largest compiled circuits.

## Note on reproducing stored CISS and GED values (ISS-8)

`mutation_pipeline._gate_unitary_fingerprint` caches gate fingerprints under the key (name, params), which ignores the gate's width. For `barrier`, the first barrier a process meets fixes the fingerprint for every later barrier. The stored CISS and GED values were produced by processes that walked the corpus in row order. `paper_bridge.warm_unitary_cache` restores that cache state by building the graphs of all references and mutants in the same order. With the cache in this state, Gate 0 reproduces 30 of 30 pairs; without it, 28 of 30 for CISS and 25 of 30 for GED. Before scoring each pair, the cache is reset to its state right after the left-hand circuit's graph was built. This keeps each score independent of which circuits were processed before it. The scoring functions themselves are not changed.

## Folders

- `protocol/`: the frozen protocol, the pilot runner and its 7 unit tests (all pass).
- `pilot/`: the 10-reference pilot (452 cases), with the gate evaluation and the protocol's own descriptive summary.
- `full/`:
  - `cases.csv`: one row per case, with scores, timings, exact TV and B_ideal, readout map, operation counts and signatures;
  - `errors.json`: exclusions;
  - `run_metadata*.json`;
  - `superseded_parts/`: the first-pass results of 4 references (`hhl_n7`, `vqe_n4` and their transpiled versions). These failed because the circuits already contain a register named `meas`; they were rerun after the register-name fix in `paper_bridge.logical_readout_circuit`.
- `manuscript/`:
  - `tables/*.tex` and `*.csv`;
  - `fig_compiler_matched.pdf` and `.png`;
  - `numbers_compiler_controls.json`;
- `REPORT.md`: the pilot decision and the main results of this step.

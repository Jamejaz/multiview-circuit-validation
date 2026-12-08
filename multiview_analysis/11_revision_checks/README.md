# Step 11: additional checks

Each folder has its scripts in `scripts/` and writes its results next to them.
`verify_revision_numbers.py` recomputes every number of the paper that comes from these results.

| Folder | Question | Main script(s) | Main result file(s) |
|---|---|---|---|
| `muskit_original_oracle` | Do the unmodified Muskit programs pass the released oracle? (Muskit's own cleaner and analyzer, release configuration) | `run_muskit_oracle_on_original.py`, `compare_identical_mutants.py`, `infer_release_configuration.py` | `original_oracle_summary.txt`, `identical_vs_original.txt`, `release_configuration.txt` |
| `canonicalization` | Do the cancelling-pair controls survive canonicalization of both circuits? | `run_canonicalization.py`, `analyze_canonicalization.py` | `canonicalization_summary.csv`, `canonicalization_mutant_effects.json` |
| `canonicalization_compiler` | Do the compiler-derived controls survive it? | `run_canon_compiler.py`, `analyze_canon_compiler.py` | `canon_compiler_summary.csv` |
| `first_order` | Single-change (first-order) corpus | `run_first_order.py`, `analyze_first_order.py` | `first_order_summary.csv`, `first_order_facts.json` |
| `qcec` | Input-independent equivalence labels (MQT QCEC 3.11, 10 s deadline) and their validation | `run_qcec.py`, `validate_qcec_labels.py`, `analyze_qcec.py`, `other_inputs.py` | `qcec_facts.json`, `validation.json`, `other_inputs.json` |
| `shot_noise_effective` | Near-threshold shot-noise check on effective mutants only | `shot_noise_effective_only.py` | `shot_noise_effective_only.json` |
| `exact_engine_fix` | Circuits affected by the corrected measurement-deferral rule of `03_exact_behavior/exact_engine.py` | `find_affected.py` | `../affected_circuits.csv` (no circuit of the study is affected) |

Requirements beyond `requirements.txt`: `mqt.qcec==3.11.0` (QCEC labels). Step 08 requires `external/fetch_external.sh`.
These runs used Python 3.13 with the pinned Qiskit 2.3.1 / Aer 0.17.2; stored pre-execution scores are reproduced exactly.

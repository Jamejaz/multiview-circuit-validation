# Frozen protocol of the compiler-control extension

- `protocol.json`: the experiment design, fixed before any compiled circuit was scored (case definitions, compiler configurations, seeds, exclusion rule, pilot gates).
- `pilot_compiler_extension.py`, `analyze_pilot.py`: the pilot runner and its descriptive analysis (calibration rule reused in `scripts/analyze_compiler_controls.py`).
- `official_metric_adapter_TEMPLATE.py`, `*_TEMPLATE.csv`: the adapter and manifest templates the runner expects; `scripts/paper_bridge.py` replaces the adapter with the study's own implementations.
- `test_scaffold.py`: seven unit tests (file selection, bit mapping, adapter contract, AUC, calibration). Run with `python -m unittest test_scaffold` from this folder.

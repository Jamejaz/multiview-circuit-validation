#!/usr/bin/env bash
# Re-runs the complete analysis, step by step. Each step writes into multiview_analysis/<step>/.
# Expected runtime: a few hours on a laptop (mutant regeneration about 1 h, GED baseline 1-2 h).
set -euo pipefail
cd "$(dirname "$0")"
PY=${PYTHON:-python}
A=multiview_analysis

echo "== 01-02: regenerate and verify mutants, replay controls, freeze populations"
$PY $A/01_mutant_regeneration/scripts/regenerate_primary_mutants.py
$PY $A/01_mutant_regeneration/scripts/replay_semantics_controls.py
$PY $A/02_populations/scripts/freeze_populations.py

echo "== 03: exact output distributions and their validation"
$PY $A/03_exact_behavior/scripts/validate_exact_engine.py
$PY $A/03_exact_behavior/scripts/validate_dfs_equals_bfs.py
$PY $A/03_exact_behavior/scripts/compute_exact_distributions.py
$PY $A/03_exact_behavior/scripts/analyze_exact_vs_sampled.py

echo "== 07 (needed from step 04 on): GED baseline on verified mutants and controls"
$PY $A/07_robustness_and_baselines/scripts/compute_ged_baseline.py

echo "== 04: cross-view agreement"
$PY $A/04_cross_view/scripts/compute_components.py
$PY $A/04_cross_view/scripts/analyze_cross_view.py
$PY $A/04_cross_view/scripts/capability_map_definitional.py

echo "== 05: matched operating points"
$PY $A/05_matched_operating_points/scripts/analyze_matched_operating_points.py

echo "== 06: circuit-level uncertainty (cluster bootstrap)"
$PY $A/06_circuit_level_uncertainty/scripts/analyze_circuit_level_uncertainty.py

echo "== 03: finite-shot observation"
$PY $A/03_exact_behavior/scripts/analyze_finite_shots.py

echo "== 07: robustness and baselines"
$PY $A/07_robustness_and_baselines/scripts/analyze_robustness.py

echo "== 08: Muskit external validation (requires external/fetch_external.sh)"
$PY $A/08_muskit_external/scripts/discover_encoding.py
$PY $A/08_muskit_external/scripts/muskit_exact.py
$PY $A/08_muskit_external/scripts/analyze_muskit.py
$PY $A/08_muskit_external/scripts/analyze_muskit_ranking.py

echo "== 10: compiler-derived controls (about 6 h on 2 cores)"
$PY $A/10_compiler_controls/scripts/verify_reproduction.py
$PY $A/10_compiler_controls/scripts/freeze_manifests.py
$PY $A/10_compiler_controls/scripts/run_compiler_controls.py --references $A/10_compiler_controls/manifests/references_pilot.csv --mutants $A/10_compiler_controls/manifests/mutants_pilot.csv --output $A/10_compiler_controls/pilot --workers 2
$PY $A/10_compiler_controls/scripts/pilot_gates.py
$PY $A/10_compiler_controls/scripts/run_compiler_controls.py --references $A/10_compiler_controls/manifests/references_full.csv --mutants $A/10_compiler_controls/manifests/mutants_full.csv --output $A/10_compiler_controls/full --workers 2
$PY $A/10_compiler_controls/scripts/analyze_compiler_controls.py --input $A/10_compiler_controls/full --output $A/10_compiler_controls/full/analysis
$PY $A/10_compiler_controls/scripts/make_outputs.py

echo "== 11: additional checks: Muskit oracle on the unmodified programs, canonicalization, single-change corpus, QCEC"
B=$A/11_revision_checks
$PY $B/muskit_original_oracle/scripts/infer_release_configuration.py
$PY $B/muskit_original_oracle/scripts/run_muskit_oracle_on_original.py
$PY $B/muskit_original_oracle/scripts/compare_identical_mutants.py
$PY $B/canonicalization/scripts/run_canonicalization.py --workers 2
$PY $B/canonicalization/scripts/analyze_canonicalization.py
$PY $B/canonicalization_compiler/scripts/run_canon_compiler.py
$PY $B/canonicalization_compiler/scripts/analyze_canon_compiler.py
$PY $B/first_order/scripts/run_first_order.py --workers 2 --k 5
$PY $B/first_order/scripts/analyze_first_order.py
$PY $B/qcec/scripts/validate_qcec_labels.py
$PY $B/qcec/scripts/run_qcec.py --deadline 10 --workers 2
$PY $B/qcec/scripts/analyze_qcec.py
$PY $B/qcec/scripts/other_inputs.py
$PY $B/shot_noise_effective/shot_noise_effective_only.py
$PY $B/exact_engine_fix/scripts/find_affected.py
(cd $B && $PY verify_revision_numbers.py)

echo "== 12: hardware experiment on VTT Q50, analysis of the stored counts (new runs: see 12_hardware_q50/README.md)"
H=$A/12_hardware_q50/scripts
$PY $H/03_analyze.py --session S1
$PY $H/03_analyze.py --session S2
$PY $H/04_combine.py --sessions S1,S2
$PY $H/05_figure.py
$PY $H/06_native_scores.py
$PY $H/07_simulated_sessions.py

echo "== 09: results ledger, tables, figures, artifact manifest"
$PY $A/09_results/scripts/manuscript_tables.py
$PY $A/09_results/scripts/latex_tables.py
$PY $A/09_results/scripts/manuscript_figures.py
$PY $A/09_results/scripts/build_ledger.py
$PY $A/09_results/scripts/build_manifest.py
echo "done"

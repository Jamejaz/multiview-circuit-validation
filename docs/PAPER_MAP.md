# Where each part of the paper comes from

Section, table and figure numbers refer to the paper. Paths are relative to `multiview_analysis/`.

## Tables

| Paper | Content | Result file(s) | Script |
|---|---|---|---|
| Table 2 | Corpus, mutation instances, effective mutants | `09_results/manuscript/tables/corpus.csv` | `09_results/scripts/manuscript_tables.py` |
| Table 3 | Application rules of the operators | (definition) | `study_code/mutation_pipeline.py` |
| Table 4 | Median scores by operator and severity | `09_results/manuscript/tables/rq1_medians.csv` | `09_results/scripts/manuscript_tables.py` |
| Table 5 | Detection within SIS blind spots | `09_results/manuscript/tables/blind_spots.csv` | same |
| Table 6 | Representation capability | `04_cross_view/capability_map_definitional.csv` | `04_cross_view/scripts/capability_map_definitional.py` |
| Table 7 | Flag rates on cancelling-pair controls | `09_results/manuscript/tables/controls_by_type.csv` | `09_results/scripts/manuscript_tables.py` |
| Table 8 | Flag rates on compiler-derived controls | `10_compiler_controls/manuscript/tables/` | `10_compiler_controls/scripts/make_outputs.py` |
| Table 9 | Blind spots at other thresholds | `09_results/manuscript/tables/threshold_sensitivity.csv` | `09_results/scripts/manuscript_tables.py` |
| Table 10 | SIS and CISS at matched control flag rates | `05_matched_operating_points/full_data_operating_points.csv`, `matched_operating_points_summary.csv`, `06_circuit_level_uncertainty/cluster_bootstrap_results.csv` | steps 05 and 06 |
| Table 11 | Measures with cancelling-pair and compiler-derived controls | `10_compiler_controls/full/analysis/` | `10_compiler_controls/scripts/analyze_compiler_controls.py` |
| Table 12 | CISS configuration ablation | `05_matched_operating_points/roc_auc.csv`, `07_robustness_and_baselines/representation_variants.csv` | steps 05 and 07 |
| Table 13 | Association with OIS | `07_robustness_and_baselines/representation_variants.csv` | `07_robustness_and_baselines/scripts/analyze_robustness.py` |
| Table 14 | All representations on the same populations | `09_results/manuscript/tables/metric_comparison.csv` | `09_results/scripts/manuscript_tables.py` |
| Table 15 | Muskit coverage by operator | `08_muskit_external/muskit_by_program_family.csv` | `08_muskit_external/scripts/analyze_muskit.py` |
| Table 16 | Muskit results per program | `08_muskit_external/muskit_by_program.csv`, `data/muskit_program_encodings.csv` | same |

## Figures

| Paper | Content | File | Script |
|---|---|---|---|
| Fig. 1 | Internal evaluation process | `paper/figures/Framework_Process.pdf` (drawing) | |
| Fig. 2 | Scores by operator and severity | `09_results/manuscript/figures/fig_scores_by_operator_severity.pdf` | `09_results/scripts/manuscript_figures.py` |
| Fig. 3 | ROC against cancelling-pair controls | `09_results/manuscript/figures/fig_roc_matched.pdf` | same |
| Fig. 4 | Sensitivity at a 10% control flag rate, both control types | `10_compiler_controls/manuscript/fig_compiler_matched.pdf` | `10_compiler_controls/scripts/make_outputs.py` |
| Fig. 5 | Runtime by qubit count and severity | `paper/figures/Fig_runtime_3panel_by_severity.pdf` | `07_robustness_and_baselines/runtime_existing.json` (data) |
| Fig. 6 | Stored vs exact OIS; identical-copy flag probability | `09_results/manuscript/figures/fig_observation_process.pdf` | `09_results/scripts/manuscript_figures.py` |
| Fig. 7 | Muskit programs | `09_results/manuscript/figures/fig_muskit_programs.pdf` | same |

## Additional checks (step 11)

| Paper | Content | Result file(s) | Script |
|---|---|---|---|
| Sec. 6.3.8, Sec. 7.2, Sec. 8 | Canonicalized comparison (cancelling-pair controls) | `11_revision_checks/canonicalization/canonicalization_summary.csv`, `canonicalization_mutant_effects.json` | `run_canonicalization.py`, `analyze_canonicalization.py` |
| Sec. 6.3.8 | Canonicalized comparison (compiler-derived controls) | `11_revision_checks/canonicalization_compiler/canon_compiler_summary.csv` | `run_canon_compiler.py`, `analyze_canon_compiler.py` |
| Sec. 6.3.8, Sec. 8 | Single-change corpus | `11_revision_checks/first_order/first_order_summary.csv`, `first_order_facts.json` | `run_first_order.py`, `analyze_first_order.py` |
| Sec. 6.3.8, Sec. 8 | Equivalence-checking labels, validation, other inputs | `11_revision_checks/qcec/qcec_facts.json`, `validation.json`, `other_inputs.json` | `run_qcec.py`, `validate_qcec_labels.py`, `analyze_qcec.py`, `other_inputs.py` |
| Sec. 6.3.9 | Shot-noise check on effective mutants | `11_revision_checks/shot_noise_effective/shot_noise_effective_only.json` | `shot_noise_effective_only.py` |
| Sec. 6.4.3, Sec. 7.2 | Muskit oracle on the unmodified programs | `11_revision_checks/muskit_original_oracle/*.txt` | `11_revision_checks/muskit_original_oracle/scripts/` |
| Sec. 5.3 | Changed output with OIS_ideal >= 0.95; 44 and 39 algorithms | `04_cross_view/cross_view_P3.csv`, `02_populations/population_semantics_controls.tsv` | `09_results/scripts/verify_review_numbers.py` |
| all of the above | Every number of these checks | (printed) | `11_revision_checks/verify_revision_numbers.py` |

## Hardware experiment (step 12)

Paths are relative to `multiview_analysis/12_hardware_q50/`.

| Paper | Content | Result file(s) | Script |
|---|---|---|---|
| Sec. 5.6 | Circuit selection, decision rule, sessions | `data/manifest.csv`, `data/selection_summary.json`, `ANALYSIS_PLAN.md`, `results/S1/run_log.jsonl`, `results/S2/run_log.jsonl` | `scripts/prepare_circuits.py`, `scripts/01_build_session.py`, `scripts/02_run_session.py` |
| Sec. 6.5.1, 6.5.2 | Detection per session and in both sessions | `results/S1/per_circuit.csv`, `results/S2/per_circuit.csv`, `results/combined_S1_S2.csv`, `results/combined_S1_S2.json` | `scripts/03_analyze.py`, `scripts/04_combine.py` |
| Table 17 | Detection by operator and control type | `results/table_hardware.tex` | `scripts/05_figure.py` |
| Fig. 8 | Detection by operator, by change in native CZ count, and AUC of predictors | `results/fig_hardware.pdf`, `results/auc_unchanged_ideal.json` | `scripts/05_figure.py` |
| Sec. 6.5 | Measures on the executed native circuits | `results/S1/native_scores.csv` | `scripts/06_native_scores.py` |
| Sec. 6.5 | Comparison with noiseless simulation | `results/simulated_sessions.csv` | `scripts/07_simulated_sessions.py` |
| Sec. 6.5 | Device output of each reference against its ideal output | `results/S1/report.md`, `results/S2/report.md` (table "Device and noise floor per reference") | `scripts/03_analyze.py` |

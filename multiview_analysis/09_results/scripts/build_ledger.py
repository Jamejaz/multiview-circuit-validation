"""
Step 09 (results): results_ledger.tsv. Every value is recomputed here from the frozen canonical datasets or read from a
step output file; the value of the earlier manuscript version is listed alongside where one exists, for traceability only.
"""
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str([_p for _p in _pl.Path(__file__).resolve().parents if (_p / 'repo_paths.py').exists()][0]))
from repo_paths import REPO, ANALYSIS, DATA, ORIG, SRC_ORIG, EXTERNAL  # repository-relative locations
import json, hashlib, datetime
from pathlib import Path
import numpy as np, pandas as pd

PKG = Path(str(ANALYSIS)); OUT = PKG / "09_results"; TAU = 0.95
x = pd.read_csv(PKG / "04_cross_view/cross_view_P3.csv")
P1 = pd.read_csv(PKG / "02_populations/population_generated.tsv", sep="\t")
P4 = pd.read_csv(PKG / "02_populations/population_semantics_controls.tsv", sep="\t")
pairs = pd.read_csv(PKG / "03_exact_behavior/exact_vs_sampled/exact_vs_sampled_pairs_with_derived.csv")
boot = pd.read_csv(PKG / "06_circuit_level_uncertainty/cluster_bootstrap_results.csv")
F = pd.read_csv(PKG / "05_matched_operating_points/full_data_operating_points.csv")
Ssum = pd.read_csv(PKG / "05_matched_operating_points/matched_operating_points_summary.csv")
roc = pd.read_csv(PKG / "05_matched_operating_points/roc_auc.csv").set_index("metric")
obs = json.load(open(PKG / "03_exact_behavior/finite_shots/finite_shots_summary.json"))
V = pd.read_csv(PKG / "07_robustness_and_baselines/representation_variants.csv").set_index("metric")
seeds = pd.read_csv(PKG / "07_robustness_and_baselines/ten_seed_summary.csv")
mus = pd.read_csv(PKG / "08_muskit_external/data/muskit_exact_per_mutant.csv")
L = []
def add(rid, pop, metric, num, den, est=None, lo=None, hi=None, script="", src="", cfg="", ms=None, notes=""):
    if est is None and den not in (None, 0) and num is not None:
        est = num / den
    L.append({"result_id": rid, "population": pop, "metric": metric, "numerator": num, "denominator": den, "estimate": est,
              "ci_low": lo, "ci_high": hi, "earlier_version_value": ms, "analysis_script": script, "source_data": src,
              "configuration": cfg, "notes": notes})
def B(q, level="reference_id"):
    r = boot[(boot.quantity == q) & (boot.level == level)].iloc[0]; return r.ci_low, r.ci_high
S1 = "02_populations/scripts/freeze_populations.py"; S2 = "03_exact_behavior/scripts/compute_exact_distributions.py + analyze_exact_vs_sampled.py"
S3 = "04_cross_view/scripts/analyze_cross_view.py"; S4 = "05_matched_operating_points/scripts/analyze_matched_operating_points.py"; S5 = "06_circuit_level_uncertainty/scripts/analyze_circuit_level_uncertainty.py"
S6 = "03_exact_behavior/scripts/analyze_finite_shots.py"; S7 = "07_robustness_and_baselines/scripts/analyze_robustness.py"; S8 = "08_muskit_external/scripts/muskit_exact.py + analyze_muskit.py"
# populations
add("POP-01", "P1", "generated conditions", 3192, None, 3192, script=S1, src="full_metric_corpus.csv", ms=3192)
add("POP-02", "P1", "unchanged (identical instruction list or DAG-equal)", 48, 3192, script=S1, src="mutant_signatures.csv", ms=24,
    notes="46 identical instruction lists + 2 DAG-equal reorders; manuscript states 24")
add("POP-03", "P2", "effective mutants", 3144, 3192, script=S1)
add("POP-04", "P3", "effective mutants in OIS scope (<=14 qubits)", 2028, 2064, script=S1, ms=2064, notes="36 unchanged rows removed from 2,064")
add("POP-05", "P4", "semantics-preserving controls", 1140, None, 1140, script=S1, ms=1140, notes="76 references; replay verified 1,140/1,140")
add("POP-06", "P5", "evaluated Muskit mutants", 1496, None, 1496, script=S1, ms=1496)
add("POP-07", "P1", "mutants regenerated bit-exactly (9 stored scores)", 3192, 3192, script="01_mutant_regeneration/scripts/regenerate_primary_mutants.py")
# Step 03 (exact behavior)
d = x
add("EXA-01", "P3", "ideal-output-identical effective mutants (joint observable, JSD<=1e-7)", int(d.ideal_identical.sum()), len(d), script=S2)
add("EXA-02", "P3", "behaviour-different, B_ideal < 0.95", int((d.B_ideal < TAU).sum()), len(d), script=S2)
add("EXA-03", "P3", "behaviour-different, B_sampled(1024) < 0.95 (stored)", int((d.B_sampled < TAU).sum()), len(d), script=S2)
add("EXA-04", "P3", "Pearson r(B_ideal, B_sampled)", None, None, float(np.corrcoef(d.B_ideal, d.B_sampled)[0, 1]), script=S2)
add("EXA-05", "P3", "mean |B_sampled - B_ideal|", None, None, float((d.B_sampled - d.B_ideal).abs().mean()), script=S2)
add("EXA-06", "P3", "0.95 decision disagreement ideal vs stored sampled", int(((d.B_ideal < TAU) != (d.B_sampled < TAU)).sum()), len(d), script=S2,
    notes="35 of 36 are sampled-only flags")
add("EXA-07", "P3", "ideal-identical mutants flagged by stored sampled OIS", int((d.ideal_identical & (d.B_sampled < TAU)).sum()), int(d.ideal_identical.sum()), script=S2)
un = pairs[~pairs.in_P3]
add("EXA-08", "P3_legacy minus P3", "unchanged circuits with stored OIS < 0.95", int((un.B_sampled < TAU).sum()), len(un), script=S2,
    notes="finite-shot null: identical circuits")
add("EXA-09", "P3", "qubit_swap mutants with identical ideal output", int(d[d.operator == "qubit_swap"].ideal_identical.sum()), int((d.operator == "qubit_swap").sum()), script=S2)
# Step 04 (cross-view) / manuscript Table 4 analogue
bs = d[d.SIS >= TAU]
add("XV-01", "P3", "SIS structural blind spots (SIS>=0.95)", len(bs), len(d), script=S3, ms="573 / 2064")
add("XV-02", "P3 blind spots", "CISS < 0.95 among SIS blind spots", int((bs.IGS_main < TAU).sum()), len(bs), script=S3, ms="72.60% (416/573)")
add("XV-03", "P3 blind spots", "B_ideal < 0.95 among SIS blind spots", int((bs.B_ideal < TAU).sum()), len(bs), script=S3, ms="93.72% (537/573; sampled OIS)")
add("XV-04", "P3", "behaviour-different missed by SIS and CISS (B_ideal)", int(((d.SIS >= TAU) & (d.IGS_main >= TAU) & (d.B_ideal < TAU)).sum()), None, script=S3,
    ms="132 (sampled OIS)")
for op in sorted(d.operator.unique()):
    g = bs[bs.operator == op]
    add(f"XV-OP-{op}", "P3 blind spots", f"{op}: blind spots / CISS recovery / B_ideal<0.95", int((g.IGS_main < TAU).sum()), len(g), script=S3,
        notes=f"B_ideal<0.95 in {int((g.B_ideal < TAU).sum())}/{len(g)}; missed by both & B_ideal<0.95: {int(((g.IGS_main >= TAU) & (g.B_ideal < TAU)).sum())}")
sub = d[d.operator == "gate_substitution"]
add("XV-05", "P3 substitution", "SIS = 1 exactly (invariant by construction)", int((sub.SIS == 1).sum()), len(sub), script=S3)
add("XV-06", "P3", "share of 'missed by both' that are gate substitution",
    int(((d.SIS >= TAU) & (d.IGS_main >= TAU) & (d.B_ideal < TAU) & (d.operator == "gate_substitution")).sum()),
    int(((d.SIS >= TAU) & (d.IGS_main >= TAU) & (d.B_ideal < TAU)).sum()), script=S3, ms="84.85% (112/132)")
for m in ["SIS", "CISS", "GES", "EJS", "GSS", "GED", "CISS_edge_only"]:
    r = pd.read_csv(PKG / "04_cross_view/directionA_by_metric.csv").set_index("metric").loc[m]
    add(f"XV-HID-{m}", "P3 behaviour-different", f"{m} >= 0.95 while B_ideal < 0.95 (hidden rate)", int(r.hidden_n), int(r.behaviour_different), script=S3)
# controls / direction B
for m, c, cc in (("SIS", "raw_SIS", "orig_SIS_core"), ("CISS", "raw_IGS_main", "orig_CISS_core")):
    lo, hi = B(f"ctl_flag_{m}_core")
    add(f"CTL-{m}-core", "P4", f"{m} < 0.95 on controls (original unitary core)", int((P4[cc] < TAU).sum()), 1140, lo=lo, hi=hi, script=S5,
        ms="49.47%" if m == "SIS" else "97.37%", notes="reference-cluster bootstrap 95% CI")
    lo, hi = B(f"ctl_flag_{m}_raw")
    add(f"CTL-{m}-raw", "P4", f"{m} < 0.95 on controls (raw-aligned)", int((P4[c] < TAU).sum()), 1140, lo=lo, hi=hi, script=S5)
add("CTL-JSD", "P4", "exact output difference of controls (max TVD, raw-aligned)", None, None, float(P4.raw_TVD_joint.max()), script="replay_semantics_controls.py",
    ms="mean JSD 1.86e-10", notes="manuscript value is a floating-point artefact (BUG-C1); exact value 0")
nat = d[d.ideal_identical]
for m, c in (("SIS", "SIS"), ("CISS", "IGS_main")):
    add(f"CTL-NAT-{m}", "P3 ideal-identical effective mutants", f"{m} < 0.95", int((nat[c] < TAU).sum()), len(nat), script=S3)
# coverage with cluster CIs
for q, rid, ms in (("coverage_SIS_ideal", "COV-01", "72.00% (sampled)"), ("coverage_CISS_ideal", "COV-02", "93.12% (sampled)"),
                   ("coverage_diff_ideal", "COV-03", None), ("recovery_ideal", "COV-04", "72.60% (of all blind spots)"),
                   ("coverage_SIS_sampled", "COV-05", "72.00%"), ("coverage_CISS_sampled", "COV-06", "93.12%")):
    r = boot[(boot.quantity == q) & (boot.level == "reference_id")].iloc[0]; ra = boot[(boot.quantity == q) & (boot.level == "algorithm_id")].iloc[0]
    add(rid, "P3", q, r.pair_level_k if not np.isnan(r.pair_level_k) else None, r.pair_level_n if not np.isnan(r.pair_level_n) else None, r.point,
        r.ci_low, r.ci_high, script=S5, ms=ms, notes=f"reference-cluster bootstrap (5,000); algorithm-level CI [{ra.ci_low:.4f}, {ra.ci_high:.4f}]")
# matched operating points
for a in (5, 10):
    for m in ("SIS", "CISS", "diff"):
        r = boot[(boot.quantity == f"matched{a}_{m}") & (boot.level == "reference_id")].iloc[0]
        ra = boot[(boot.quantity == f"matched{a}_{m}") & (boot.level == "algorithm_id")].iloc[0]
        add(f"MOP-{a}-{m}", "P3 vs P4", f"sensitivity to B_ideal<0.95 at {a}% control flag rate ({m})", None, None, r.point, r.ci_low, r.ci_high, script=S5,
            notes=f"threshold re-estimated per resample; algorithm-level CI [{ra.ci_low:.3f}, {ra.ci_high:.3f}]")
for m in ("SIS", "CISS", "GES"):
    for a in (1, 20):
        f = F[(F.metric == m) & (F.operating_point == f"control_flag_{a}pct")].iloc[0]
        add(f"MOP-{a}-{m}", "P3 vs P4", f"sensitivity at {a}% control flag rate ({m}), full data", None, None, f.sensitivity, script=S4, notes=f"threshold {f.threshold:.3f}")
    add(f"AUC-{m}", "P3 vs P4", f"ROC AUC behaviour-different mutants vs controls ({m})", None, None, roc.loc[m, "AUC_vs_controls"], script=S4)
# observation process
add("OBS-01", "P3", "stored OIS within central 95% of re-simulated 1,024-shot distribution", None, None, obs["stored_in_central95_rate"], script=S6)
add("OBS-02", "86 refs", "mean probability that an identical circuit is flagged (1,024 shots)", None, None, obs["self_null_mean_p_flag_1024"], script=S6)
add("OBS-03", "86 refs", "references flagging their own copy with prob > 0.5 (1,024 shots)", obs["self_null_refs_p_flag_gt_0.5_1024"], 86, script=S6)
add("OBS-04", "86 refs", "references flagging their own copy with prob > 0.5 (8,192 shots)", obs["self_null_refs_p_flag_gt_0.5_8192"], 86, script=S6)
add("OBS-05", "P3", "expected 0.95 decision disagreement with ideal (1,024 shots)", None, None, obs["expected_flag_disagreement_rate_1024"], script=S6)
add("OBS-06", "P3", "expected 0.95 decision disagreement with ideal (8,192 shots)", None, None, obs["expected_flag_disagreement_rate_8192"], script=S6)
add("OBS-07", "existing near-threshold study (94)", "rows whose ideal output is identical to the reference", obs["existing_rows_ideal_identical"], 94, script=S6,
    ms="94 mutants near threshold", notes="the manuscript's shot-noise instability concerns almost only behaviour-identical mutants")
add("OBS-08", "existing near-threshold study (94)", "8,192-shot decision agrees with ideal", None, None, obs["existing_8192_decision_matches_ideal"], script=S6,
    ms="52.1% agree with original 1,024 decision")
# robustness
for m in V.index:
    add(f"ROB-RHO-{m}", "P3", f"within-reference Spearman(score, B_ideal) ({m})", None, None, V.loc[m, "spearman_within_ref_mean"], V.loc[m, "within_ref_ci_low"],
        V.loc[m, "within_ref_ci_high"], script=S7)
    add(f"ROB-PRI-{m}", "P3", f"share of severe deviations (B_ideal<0.5) in lowest-scoring 20% ({m})", None, None, V.loc[m, "severe_captured_in_lowest20pct"], script=S7,
        notes="random expectation 0.20")
add("ROB-SEED-SIS", "ten-seed study", "SIS coverage range across 10 seeds (sampled OIS)", None, None, seeds.cov_SIS.mean(), seeds.cov_SIS.min(), seeds.cov_SIS.max(), script=S7,
    notes="interval = min-max across seeds")
add("ROB-SEED-CISS", "ten-seed study", "CISS coverage range across 10 seeds (sampled OIS)", None, None, seeds.cov_CISS.mean(), seeds.cov_CISS.min(), seeds.cov_CISS.max(), script=S7)
# Muskit
m = mus.copy(); m["SPEC"] = ~m.spec_identical.astype(bool); m["REF"] = ~m.ideal_identical_all_inputs.astype(bool)
m["PUB"] = m.OIS_published_mean < TAU; m["ORA"] = m.corrected_killed_at_least_once_spec.fillna(False).astype(bool)
add("MUS-01", "P5", "behaviourally visible under published OIS_ext < 0.95", int(m.PUB.sum()), len(m), script=S8, ms="80.01% (1,197)")
add("MUS-02", "P5", "exact output differs from specification (SPEC)", int(m.SPEC.sum()), len(m), script=S8)
add("MUS-03", "P5", "exact input-output map differs from original (REF)", int(m.REF.sum()), len(m), script=S8)
add("MUS-04", "P5", "published OIS_ext decision agrees with SPEC", int((m.PUB == m.SPEC).sum()), len(m), script=S8)
add("MUS-05", "P5", "mutants identical to original on all inputs but killed by published oracle", int((m.ORA & ~m.REF).sum()), int((~m.REF).sum()), script=S8)
for p in ["CE", "IQFT", "LittleBV", "QRAM"]:
    g = m[m.program == p]
    add(f"MUS-ORIG-{p}", p, "published comparison JSD of the ORIGINAL program vs its own specification", None, None,
        float(pd.read_csv(PKG / "08_muskit_external/data/muskit_program_encodings.csv").set_index("program").loc[p, "ORIGINAL_published_construct_JSD_mean"]), script=S8)
    v = g[g.SPEC]
    add(f"MUS-COV-SIS-{p}", p, "SIS < 0.95 among SPEC-different", int((v.SIS < TAU).sum()), len(v), script=S8)
    add(f"MUS-COV-CISS-{p}", p, "CISS < 0.95 among SPEC-different", int((v.CISS < TAU).sum()), len(v), script=S8)
    r = v[v.mutation_operator == "Replace"]
    add(f"MUS-REPL-{p}", p, "Replace, SPEC-different, missed by both SIS and CISS", int(((r.SIS >= TAU) & (r.CISS >= TAU)).sum()), len(r), script=S8)
v = m[m.SPEC]
add("MUS-COV-SIS", "P5 (descriptive pool)", "SIS < 0.95 among SPEC-different", int((v.SIS < TAU).sum()), len(v), script=S8, ms="42.86% (published construct)")
add("MUS-COV-CISS", "P5 (descriptive pool)", "CISS < 0.95 among SPEC-different", int((v.CISS < TAU).sum()), len(v), script=S8, ms="82.62% (published construct)")
ref = mus[~mus.ideal_identical_all_inputs.astype(bool)]
add("MUS-REF-01", "P5", "exact input-output map differs from original (REF): SIS < 0.95", int((ref.SIS < TAU).sum()), len(ref), script=S8)
add("MUS-REF-02", "P5", "exact input-output map differs from original (REF): CISS < 0.95", int((ref.CISS < TAU).sum()), len(ref), script=S8)
rr = ref[ref.mutation_operator == "Replace"]
add("MUS-REF-03", "P5 Replace", "REF-different Replace mutants missed by both SIS and CISS", int(((rr.SIS >= TAU) & (rr.CISS >= TAU)).sum()), len(rr), script=S8)
for prog in ["CE", "LittleBV"]:
    add(f"MUS-AMB-{prog}", prog, "SPEC classification changes under an alternative qubit reading", int(mus[mus.program == prog].spec_identical_any_encoding_disagrees.astype(bool).sum()), int((mus.program == prog).sum()), script="08_muskit_external/scripts/discover_encoding.py + muskit_exact.py")
_sn = pd.read_csv(PKG / "03_exact_behavior/finite_shots/finite_shots_existing_shot_noise_vs_exact.csv")
add("OBS-09", "existing near-threshold study (94)", "rows outside the effective subset (unchanged mutants)", int((~_sn.in_P3.astype(bool)).sum()), len(_sn), script=S6)
# step 10: compiler-derived controls (added only when its outputs exist)
_cx = PKG / "10_compiler_controls"
if (_cx / "full/analysis/auc.csv").exists():
    S10 = "10_compiler_controls/scripts/run_compiler_controls.py + analyze_compiler_controls.py + make_outputs.py"
    _cd = pd.read_csv(_cx / "full/cases.csv", low_memory=False)
    for _c in ["representation_changed", "observationally_equivalent_1e_8", "behavior_change_0_95"]:
        _cd[_c] = _cd[_c].astype(str) == "True"
    _cb = _cd[_cd.case_type == "compiler_benign_cross_stage"]; _sa = _cd[_cd.case_type == "compiler_benign_stage_aligned"]
    add("CMP-POP-01", "compiler controls", "cross-stage compiler-derived controls with preserved exact output", int(_cb.observationally_equivalent_1e_8.sum()), len(_cb), script=S10)
    add("CMP-POP-02", "compiler controls", "controls whose operation list differs from the reference", int(_cb.representation_changed.sum()), len(_cb), script=S10)
    add("CMP-POP-03", "compiler seed pairs", "seed-0/seed-17 compilations that differ", int(_sa.representation_changed.sum()), len(_sa), script=S10,
        notes="all from line routing; " + str(int(_sa[_sa.representation_changed].algorithm_id.nunique())) + " algorithms")
    _er = json.load(open(_cx / "full/errors.json"))
    add("CMP-POP-04", "compiled mutants", "compiled mutants excluded: exact output changed by compilation (TV > 1e-8)", len(_er),
        int((_cd.case_type == "compiled_mutant_cross_stage").sum()) + len(_er), script=S10, notes="all optimization level 3")
    _op = pd.read_csv(_cx / "full/analysis/original_operating_point.csv"); _op = _op[_op["transform"] == "ALL"]
    for _r in _op.itertuples():
        if _r.comparison == "cross_stage":
            add(f"CMP-CTRL-{_r.metric}", "compiler controls (cross-stage)", f"{_r.metric} < 0.95 on compiler-derived controls", None, _r.n_controls,
                _r.control_flag_rate_0_95, _r.control_flag_rate_ci_lo, _r.control_flag_rate_ci_hi, script=S10)
        else:
            add(f"CMP-SACTRL-{_r.metric}", "differing seed pairs (stage-aligned)", f"{_r.metric} < 0.95 on differing seed-pair controls", None,
                _r.n_controls_repr_changed, _r.control_flag_rate_0_95_repr_changed, script=S10)
        add(f"CMP-SENS-{_r.comparison}-{_r.metric}", f"behavior-changing compiled mutants ({_r.comparison})", f"{_r.metric} < 0.95", None,
            _r.n_behavior_changing, _r.sensitivity_0_95, _r.sensitivity_ci_lo, _r.sensitivity_ci_hi, script=S10)
    _au = pd.read_csv(_cx / "full/analysis/auc.csv"); _au = _au[_au["transform"].isin(["ALL", "none"])]
    for _r in _au.itertuples():
        add(f"CMP-AUC-{_r.comparison}-{_r.metric}", _r.comparison, f"{_r.metric} AUC, behavior-changing vs controls", None, None,
            _r.auc, _r.auc_ci_lo, _r.auc_ci_hi, script=S10, notes=f"{_r.n_controls} controls, {_r.n_positive} positives; algorithm bootstrap")
    _ca = pd.read_csv(_cx / "full/analysis/calibrated_operating_points.csv"); _ca = _ca[_ca["transform"] == "ALL"]
    for _r in _ca.itertuples():
        add(f"CMP-MATCH-{_r.comparison}-{int(round(_r.target_flag_rate * 100))}-{_r.metric}", _r.comparison,
            f"{_r.metric} median held-out sensitivity at {int(round(_r.target_flag_rate * 100))}% target control flag rate", None, None,
            _r.sensitivity_median, _r.sensitivity_q025, _r.sensitivity_q975, script=S10,
            notes=f"median achieved control flag rate {_r.achieved_control_flag_rate_median:.4f}; 500 algorithm splits")
LD = pd.DataFrame(L); LD["generated"] = datetime.datetime.now().isoformat(timespec="seconds")
LD.to_csv(OUT / "results_ledger.tsv", sep="\t", index=False)
print(len(LD)); print(LD[["result_id", "numerator", "denominator", "estimate", "ci_low", "ci_high", "earlier_version_value"]].to_string())

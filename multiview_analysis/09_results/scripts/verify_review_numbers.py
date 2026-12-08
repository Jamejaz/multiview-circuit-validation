"""Recomputes, from the stored data, every number added to the paper in the revision, and prints its source file.
Run from the repository root:  python multiview_analysis/09_results/scripts/verify_review_numbers.py"""
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str([_p for _p in _pl.Path(__file__).resolve().parents if (_p / 'repo_paths.py').exists()][0]))
from repo_paths import ANALYSIS
import json
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score

A = Path(ANALYSIS)
def show(claim, value, source):
    print(f"- {claim}: {value}\n    source: {source}")

# 1. 86 OIS-compatible references, 14 with dynamic operations, 76 with controls
r = pd.read_csv(A / "03_exact_behavior/exact_distributions/exact_references.csv")
p4 = set(pd.read_csv(A / "02_populations/population_semantics_controls.tsv", sep="\t").reference_id)
dyn = r[(r.branch_measures > 0) | (r.resets > 0) | (r.conditionals > 0)]
rc = r[(r.resets > 0) | (r.conditionals > 0)]
show("OIS-compatible references", len(r), "03_exact_behavior/exact_distributions/exact_references.csv")
show("with mid-circuit measurement, reset or conditional", len(dyn), "same file (branch_measures, resets, conditionals)")
show("with reset or conditional (no controls)", len(rc), "same file")
show("with only mid-circuit measurement (have controls)", int(dyn.reference_id.isin(p4).sum()), "same file + 02_populations/population_semantics_controls.tsv")
show("references with controls", len(p4), "02_populations/population_semantics_controls.tsv")

# 2. behavior-changing definition: 0.95 vs any exact difference
x = pd.read_csv(A / "04_cross_view/cross_view_P3.csv")
ident = x.ideal_identical.astype(bool)
show("effective mutants with exact difference but OIS_ideal >= 0.95", int(((x.B_ideal >= 0.95) & ~ident).sum()), "04_cross_view/cross_view_P3.csv")
for m, lab in [("SIS", "SIS"), ("IGS_main", "CISS"), ("GES_baseline", "GES"), ("GED_baseline", "GED")]:
    a = 100 * (x[x.B_ideal < 0.95][m] < 0.95).mean(); b = 100 * (x[~ident][m] < 0.95).mean()
    show(f"{lab} coverage, OIS_ideal<0.95 vs any exact difference", f"{a:.2f}% vs {b:.2f}%", "04_cross_view/cross_view_P3.csv")

# 3. Table 12 AUC (mutants only) vs Table 14 AUC (mutants vs cancelling-pair controls)
y = (x.B_ideal < 0.95).astype(int)
for col, lab in [("IGS_main", "main"), ("IGS_equal_weights", "equal weights"), ("IGS_no_unitary", "without unitary"),
                 ("IGS_no_usage", "without usage"), ("IGS_topology_only", "edge only")]:
    show(f"Table 12 ROC-AUC, CISS {lab} (behavior-changing vs unchanged mutants)", f"{roc_auc_score(y, 1 - x[col]):.3f}", "04_cross_view/cross_view_P3.csv")
auc = pd.read_csv(A / "05_matched_operating_points/roc_auc.csv").set_index("metric")
show("Table 14 AUC, CISS (behavior-changing mutants vs cancelling-pair controls)", f"{auc.loc['CISS', 'AUC_vs_controls']:.3f}", "05_matched_operating_points/roc_auc.csv")

# 4. tied scores explain the 0.0 matched values
P4 = pd.read_csv(A / "02_populations/population_semantics_controls.tsv", sep="\t")
v = P4.raw_IGS_topology_only
show("cancelling-pair controls with CISS edge-only = 0 (ties at the top deviation)", f"{100 * (v == 0).mean():.1f}%", "02_populations/population_semantics_controls.tsv")
cx = A / "10_compiler_controls/full/cases.csv"
if cx.exists():
    d = pd.read_csv(cx, low_memory=False); c = d[d.case_type == "compiler_benign_cross_stage"]
    show("compiler controls with SIS = 0", f"{100 * (c.score_SIS == 0).mean():.1f}%", "10_compiler_controls/full/cases.csv")
    show("compiler controls with GSS = 0", f"{100 * (c.score_GSS == 0).mean():.1f}%", "same file")
    show("lowest GED score on compiler controls", f"{c.score_GED.min():.3f}", "same file")

# 5. Tables 10 and 14 vs Table 11 at matched control flag rates
F = pd.read_csv(A / "05_matched_operating_points/full_data_operating_points.csv")
S = pd.read_csv(A / "05_matched_operating_points/matched_operating_points_summary.csv"); S = S[S.controls == "raw_aligned"]
diffs = []
for m in ["SIS", "CISS", "GSS", "EJS", "GES", "GED"]:
    for a, tag in [(0.05, "5pct"), (0.1, "10pct")]:
        full = 100 * F[(F.metric == m) & (F.operating_point == f"control_flag_{tag}")].sensitivity.iloc[0]
        med = 100 * S[(S.metric == m) & (S.alpha == a)].sensitivity_median.iloc[0]
        diffs.append(abs(full - med))
        show(f"{m} at {int(a*100)}%: threshold on all controls (Tables 10, 14) vs median of 500 split-half calibrations", f"{full:.1f}% vs {med:.1f}%",
             "05_matched_operating_points/full_data_operating_points.csv and matched_operating_points_summary.csv")
show("largest difference between the two estimates", f"{max(diffs):.2f} percentage points", "same files")
cal = A / "10_compiler_controls/full/analysis/calibrated_operating_points.csv"
if cal.exists():
    k = pd.read_csv(cal); k = k[(k.comparison == "reference_cancelling_pairs") & (k.target_flag_rate == 0.1)]
    for rr in k.itertuples():
        show(f"Table 11 {rr.metric} at 10% (median of 500 splits, 76 references with controls, 39 algorithms)", f"{100 * rr.sensitivity_median:.1f}%",
             "10_compiler_controls/full/analysis/calibrated_operating_points.csv")

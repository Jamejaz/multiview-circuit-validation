"""Evaluate the frozen pilot gates of protocol.json on the pilot output (no thresholds changed)."""
import json, sys, subprocess
from pathlib import Path
import pandas as pd
H = Path(__file__).resolve().parents[1]
d = pd.read_csv(H / "pilot/cases.csv", low_memory=False); errs = json.load(open(H / "pilot/errors.json"))
g0 = json.load(open(H / "gate0_reproduction/reproduction_summary.json"))
for c in ["representation_changed", "observationally_equivalent_1e_8"]:
    d[c] = d[c].astype(str) == "True"
n_sel = pd.read_csv(H / "manifests/references_pilot.csv").shape[0]
cb = d[d.case_type == "compiler_benign_cross_stage"]
valid_cfgs = cb.groupby("circuit_id")["transform"].nunique()
G1 = int((valid_cfgs >= 2).sum())
G2 = int(cb[cb.representation_changed].circuit_id.nunique())
ref_beh = [e for e in errs if e["stage"] == "reference_behaviour_changed_by_compiler"]
G3_viol = int((~d[d.case_type.str.startswith("compiler_benign")].observationally_equivalent_1e_8).sum())
sa = d[d.case_type == "compiler_benign_stage_aligned"]
sa_inf = sa[sa.representation_changed]
gates = {
 "G0_reproduction": {"value": g0["gate0"], "pass": g0["gate0"] == "PASS"},
 "G1_refs_with_valid_controls_in_2plus_settings": {"value": f"{G1}/{n_sel}", "rule": ">= 8/10", "pass": G1 >= 8},
 "G2_refs_with_nontrivial_control": {"value": f"{G2}/{n_sel}", "rule": ">= 5", "pass": G2 >= 5},
 "G3_retained_controls_violating_output": {"value": G3_viol, "compiler_changed_reference_output": len(ref_beh),
     "compiler_changed_mutant_output_excluded": sum(e["stage"] == "mutant_behaviour_changed_by_compiler" for e in errs),
     "rule": "0 retained violations; failures documented and excluded", "pass": G3_viol == 0},
 "G4_original_metrics_unchanged": {"value": "bridge executes study code; Gate 0 30/30 on all six scores and B_ideal", "pass": g0["all_pass"]},
 "G5_cross_stage_feasible": {"value": f"{len(cb)} controls, {int(cb.representation_changed.sum())} with changed representation", "pass": int(cb.representation_changed.sum()) > 0},
 "G5_stage_aligned_feasible": {"value": f"{len(sa_inf)}/{len(sa)} seed-pair controls differ; by transform: " +
     json.dumps(sa.groupby("transform")["representation_changed"].sum().astype(int).to_dict()),
     "pass": len(sa_inf) > 0,
     "note": "only transforms with differing seed-pair outputs can support a stage-aligned control analysis"},
}
decision = "GO" if all(v["pass"] for v in gates.values()) else "HOLD"
out = {"gates": gates, "decision": decision,
       "pilot_behavior_changing_mutants": int(d[(d.case_type == "original_mutant") & (d.B_ideal < .95)].shape[0]),
       "pilot_mutants": int((d.case_type == "original_mutant").sum()),
       "exclusions": pd.Series([e["stage"] for e in errs]).value_counts().to_dict()}
json.dump(out, open(H / "pilot/pilot_gates.json", "w"), indent=1)
print(json.dumps(out, indent=1))
# the protocol's own descriptive analysis on a column-mapped copy (kept for traceability)
s = d.rename(columns={"behavior_change_0_95": "behavioral_change_at_0_95"}).copy()
s["behavioral_change_at_0_95"] = s["behavioral_change_at_0_95"].astype(str)
s.to_csv(H / "pilot/pilot_cases_scaffold_format.csv", index=False)
subprocess.run([sys.executable, str(H / "protocol/analyze_pilot.py"), "--input", str(H / "pilot/pilot_cases_scaffold_format.csv"),
                "--output", str(H / "pilot/scaffold_summary.json")], check=True)

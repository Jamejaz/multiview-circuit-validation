"""Summaries for the first-order corpus, computed exactly as for the primary corpus:
coverage at 0.95, structural blind spots, AUC against the cancelling-pair controls (stored raw-aligned scores, as in
Table 14), sensitivity at thresholds that flag 5% and 10% of the controls (all controls; and median of 500 algorithm-level
split-half calibrations with the step-05 seed and rule)."""
import json
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
H = Path(__file__).resolve().parents[1]; A = H.parents[1]; TAU = 0.95
M = {"SIS": "raw_SIS", "CISS": "raw_IGS_main", "GSS": "raw_GSD", "EJS": "raw_EJS", "GES": "raw_GES", "GED": "raw_GED"}
d = pd.read_csv(H / "first_order_mutants.csv"); d = d[d.status == "ok"]
P4 = pd.read_csv(A / "02_populations/population_semantics_controls.tsv", sep="\t").merge(
    pd.read_csv(A / "07_robustness_and_baselines/ged_controls_raw_aligned.csv"), on="control_id", how="left")
P4["algorithm_id"] = P4.reference_id.str.replace("_transpiled", "").str[:-5]
d["algorithm_id"] = d.reference_id.str.replace("_transpiled", "")
eff = d[d.effective]; pos = eff[eff.B_ideal < TAU]
def thr(s, a):
    s = np.sort(s); k = int(np.floor(a * len(s))); return s[k] if k < len(s) else np.inf
out = {"generated": int(len(d)), "effective": int(len(eff)), "behavior_changing": int(len(pos)),
       "unchanged_output_effective": int((eff.tv_exact <= 1e-9).sum()),
       "changed_but_OIS_ge_0_95": int(((eff.tv_exact > 1e-9) & (eff.B_ideal >= TAU)).sum()),
       "references": int(d.reference_id.nunique()), "by_operator": {}}
for op, g in eff.groupby("operator"):
    p = g[g.B_ideal < TAU]
    out["by_operator"][op] = {"effective": int(len(g)), "behavior_changing": int(len(p)),
                              "SIS_cov": float((p.score_SIS < TAU).mean()) if len(p) else None,
                              "CISS_cov": float((p.score_CISS < TAU).mean()) if len(p) else None}
rows = []
algos = np.array(sorted(set(pos.algorithm_id) | set(P4.algorithm_id)))
rng = np.random.default_rng(20260928); splits = [rng.permutation(algos) for _ in range(500)]
for m, cc in M.items():
    c = P4[cc].values; p = pos[f"score_{m}"].values
    r = {"metric": m, "coverage_0_95": float((p < TAU).mean()), "control_flag_0_95": float((c < TAU).mean()),
         "AUC_vs_controls": float(roc_auc_score(np.r_[np.zeros(len(c)), np.ones(len(p))], np.r_[1 - c, 1 - p]))}
    for a in (0.05, 0.10):
        t = thr(c, a); r[f"sens_{int(a*100)}_all_controls"] = float((p < t).mean())
        sens = []
        for perm in splits:
            cal = set(perm[:len(perm) // 2]); ev = set(perm[len(perm) // 2:])
            t = thr(P4[P4.algorithm_id.isin(cal)][cc].values, a); pe = pos[pos.algorithm_id.isin(ev)]
            if len(pe): sens.append(float((pe[f"score_{m}"] < t).mean()))
        r[f"sens_{int(a*100)}_split_median"] = float(np.median(sens))
    rows.append(r)
S = pd.DataFrame(rows); S.to_csv(H / "first_order_summary.csv", index=False)
bs = pos[pos.score_SIS >= TAU]
out["SIS_blind_spots_among_behavior_changing"] = int(len(bs))
out["blind_spots_also_missed_by_CISS"] = int((bs.score_CISS >= TAU).sum())
out["of_which_gate_substitution"] = int(((bs.score_CISS >= TAU) & (bs.operator == "gate_substitution")).sum())
out["substitution_behavior_changing"] = int((pos.operator == "gate_substitution").sum())
out["substitution_SIS_flagged"] = int(((pos.operator == "gate_substitution") & (pos.score_SIS < TAU)).sum())
json.dump(out, open(H / "first_order_facts.json", "w"), indent=2)
print(S.round(3).to_string()); print(json.dumps(out, indent=2))

"""Summaries of the canonicalized comparison: per condition (raw / cancel / merge) and measure:
control flag rate at 0.95, AUC (behavior-changing mutants vs cancelling-pair controls), sensitivity at full-data thresholds
that flag 5% and 10% of the controls (as Tables 10 and 14), and what canonicalization does to the mutants."""
import json
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
H = Path(__file__).resolve().parents[1]; A = H.parents[1]; TAU = 0.95
M = ["SIS", "CISS", "GSS", "EJS", "GES", "GED"]
d = pd.read_csv(H / "canonicalization_scores.csv")
x = pd.read_csv(A / "04_cross_view/cross_view_P3.csv")[["mutant_id", "B_ideal", "ideal_identical", "operator"]]
d = d.merge(x, left_on="pair_id", right_on="mutant_id", how="left")
def thr(s, a):
    s = np.sort(s); k = int(np.floor(a * len(s))); return s[k] if k < len(s) else np.inf
rows = []
for cond, g in d.groupby("condition"):
    ctl = g[g.kind == "control"]; pos = g[(g.kind == "mutant") & (g.B_ideal < TAU)]
    for m in M:
        c = ctl[f"score_{m}"].values; p = pos[f"score_{m}"].values
        r = {"condition": cond, "metric": m, "controls": len(c), "positives": len(p),
             "control_flag_rate_0_95": float((c < TAU).mean()), "coverage_0_95": float((p < TAU).mean()),
             "AUC": float(roc_auc_score(np.r_[np.zeros(len(c)), np.ones(len(p))], np.r_[1 - c, 1 - p]))}
        for a in (0.05, 0.10):
            t = thr(c, a); r[f"thr_{int(a*100)}"] = t; r[f"ctl_rate_{int(a*100)}"] = float((c < t).mean()); r[f"sens_{int(a*100)}"] = float((p < t).mean())
        rows.append(r)
S = pd.DataFrame(rows); S.to_csv(H / "canonicalization_summary.csv", index=False)
mut = d[d.kind == "mutant"]
info = {}
for cond in ("cancel", "merge"):
    g = mut[mut.condition == cond]
    info[cond] = {"mutants": int(len(g)), "identical_to_reference_after": int(g.identical_after.sum()),
                  "identical_after_but_behavior_changing": int((g.identical_after & (g.B_ideal < TAU)).sum()),
                  "behavior_changing_mutants": int((g.B_ideal < TAU).sum()),
                  "controls_identical_after": int(d[(d.kind == "control") & (d.condition == cond)].identical_after.sum()),
                  "controls": int((d[(d.kind == "control") & (d.condition == cond)]).shape[0]),
                  "max_tv_canon_vs_uncanon": float(d[d.condition == cond].tv_canon_vs_uncanon.max()),
                  "identical_after_by_operator": g[g.identical_after].operator.value_counts().to_dict()}
json.dump(info, open(H / "canonicalization_mutant_effects.json", "w"), indent=2)
print(S.round(3).to_string()); print(json.dumps(info, indent=2))

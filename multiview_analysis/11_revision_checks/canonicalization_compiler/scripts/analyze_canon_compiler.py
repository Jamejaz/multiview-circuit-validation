"""AUC and control flag rates for compiler-derived controls, raw vs canonicalized, on the same sampled pairs.
Stage-aligned comparisons keep the step-10 rule: only transforms whose stage-aligned controls change the representation,
and only controls that change it."""
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
H = Path(__file__).resolve().parents[1]; M = ["SIS", "CISS", "GSS", "EJS", "GES", "GED"]
d = pd.read_csv(H / "canon_compiler_cases.csv")
rows = []
for cmp_, bt, mt in [("cross_stage", "compiler_benign_cross_stage", "compiled_mutant_cross_stage"),
                     ("stage_aligned", "compiler_benign_stage_aligned", "compiled_mutant_stage_aligned")]:
    g = d[d.case_type.isin([bt, mt])]
    if cmp_ == "stage_aligned":
        tfs = sorted(d[(d.case_type == bt) & d.representation_changed]["transform"].unique())
        g = g[g["transform"].isin(tfs) & ((g.case_type != bt) | g.representation_changed)]
    c = g[g.case_type == bt]; p = g[g.case_type == mt]
    for m in M:
        for lab, col in [("raw", f"score_{m}"), ("canonical", f"canon_{m}")]:
            cs, ps = c[col].values, p[col].values
            rows.append({"comparison": cmp_, "metric": m, "scores": lab, "controls": len(cs), "positives": len(ps),
                         "controls_identical_after": int(c.identical_after.sum()) if lab == "canonical" else None,
                         "control_flag_rate_0_95": float((cs < .95).mean()), "coverage_0_95": float((ps < .95).mean()),
                         "AUC": float(roc_auc_score(np.r_[np.zeros(len(cs)), np.ones(len(ps))], np.r_[1 - cs, 1 - ps]))})
S = pd.DataFrame(rows); S.to_csv(H / "canon_compiler_summary.csv", index=False)
print(S.pivot_table(index=["comparison", "metric"], columns="scores", values=["AUC", "control_flag_rate_0_95"]).round(3).to_string())
print(S.groupby(["comparison"]).first()[["controls", "positives"]]); print(S[S.scores == "canonical"].groupby("comparison").controls_identical_after.first())

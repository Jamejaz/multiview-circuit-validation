"""Summaries of the equivalence-checking labels. Label per effective mutant:
  equivalent      QCEC proves the observable identical for every computational-basis input (incl. up to global phase)
  not_equivalent  QCEC finds the circuits not equivalent
  undecided       no result within the 10 s deadline (cooperative timeout 'no_information' or the hard deadline),
                  or a result that took longer than 10 s in the earlier 20 s pass (treated as undecided)
  unsupported     classically controlled operations, or different register sizes
Validation on 300 random small pairs against the exact all-input distributions (validation.json): no false 'equivalent'.
Then: agreement with the exact all-zero output (<= 14 qubits), and coverage / AUC / matched sensitivity with QCEC
non-equivalence as the positive label, including the 47 large references."""
import json
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
H = Path(__file__).resolve().parents[1]; A = H.parents[1]; TAU = 0.95; DEADLINE = 10.0
L = pd.DataFrame([json.loads(l) for l in open(H / "qcec_labels.jsonl")]).drop_duplicates("mutant_id", keep="last")
def lab(r):
    if r["status"] == "unsupported": return "unsupported"
    if r["status"] != "ok" or "no_information" in str(r.get("equivalence")) or (r.get("seconds") or 0) > DEADLINE: return "undecided"
    return "not_equivalent" if "not_equivalent" in r["equivalence"] else "equivalent"
L["label"] = L.apply(lab, axis=1)
g = pd.read_csv(A / "02_populations/population_generated.tsv", sep="\t"); g = g[g.mutation_status == "EFFECTIVE"]
corp = pd.read_csv(A.parent / "study_results/full_metric_corpus.csv").rename(columns={"name": "reference_id", "anomaly": "operator"})
ged = pd.read_csv(A.parent / "study_results/ged_baseline_corpus.csv") if (A.parent / "study_results/ged_baseline_corpus.csv").exists() else None
d = g.merge(L[["mutant_id", "label", "method", "detail"]], on="mutant_id", how="left")
x = pd.read_csv(A / "04_cross_view/cross_view_P3.csv")
d = d.merge(x[["mutant_id", "B_ideal", "ideal_identical", "SIS", "IGS_main", "GSD_baseline", "EJS_baseline", "GES_baseline", "GED_baseline"]], on="mutant_id", how="left")
out = {"effective": int(len(d)), "labelled": int(d.label.notna().sum()), "labels": d.label.value_counts().to_dict(),
       "labels_by_size": d.groupby(d.qubits > 14).label.value_counts().unstack().fillna(0).astype(int).rename(index={False: "<=14q", True: ">14q"}).to_dict("index"),
       "unsupported_detail": d[d.label == "unsupported"].detail.value_counts().to_dict()}
e = d[d.qubits <= 14]
ct = pd.crosstab(e.label, np.where(e.ideal_identical, "allzero_identical", np.where(e.B_ideal < TAU, "allzero_changed_lt_0_95", "allzero_changed_ge_0_95")))
out["agreement_with_allzero_exact_<=14q"] = ct.to_dict()
out["not_equivalent_but_allzero_identical"] = int(((e.label == "not_equivalent") & e.ideal_identical.astype(bool)).sum())
out["equivalent_but_allzero_changed"] = int(((e.label == "equivalent") & ~e.ideal_identical.astype(bool)).sum())
json.dump(out, open(H / "qcec_facts.json", "w"), indent=2, default=int); print(json.dumps(out, indent=2, default=int))
d.to_csv(H / "qcec_labels_joined.csv", index=False)

# pre-execution scores for all 3,144 effective mutants (also > 14 qubits)
c = corp.merge(pd.read_csv(A.parent / "study_results/ged_baseline_corpus.csv").rename(columns={"name": "reference_id", "anomaly": "operator"}),
               on=["reference_id", "operator", "severity"], how="left")
d2 = g.merge(L[["mutant_id", "label"]], on="mutant_id").merge(c[["reference_id", "operator", "severity", "SIS", "IGS_main", "GSD_baseline", "EJS_baseline", "GES_baseline", "GED_baseline"]],
                                                              on=["reference_id", "operator", "severity"], how="left")
M = {"SIS": "SIS", "CISS": "IGS_main", "GSS": "GSD_baseline", "EJS": "EJS_baseline", "GES": "GES_baseline", "GED": "GED_baseline"}
cov = {}
for lab_, sub in [("not_equivalent", d2[d2.label == "not_equivalent"]), ("equivalent", d2[d2.label == "equivalent"])]:
    for sz, s in [("all", sub), ("<=14q", sub[sub.qubits <= 14]), (">14q", sub[sub.qubits > 14])]:
        cov[f"{lab_}|{sz}"] = {"n": int(len(s)), **{m: float((s[col] < TAU).mean()) if len(s) else None for m, col in M.items()}}
out2 = {"flag_rate_at_0_95_by_label": cov}
# AUC: QCEC-equivalent mutants as input-independent behavior-preserving controls vs QCEC-non-equivalent mutants, all sizes
ne = d2[d2.label == "not_equivalent"]; eq = d2[d2.label == "equivalent"]
if len(eq) and len(ne):
    out2["AUC_nonequivalent_vs_equivalent"] = {m: float(roc_auc_score(np.r_[np.zeros(len(eq)), np.ones(len(ne))], np.r_[1 - eq[col], 1 - ne[col]])) for m, col in M.items()}
out2["equivalent_by_operator"] = eq.operator.value_counts().to_dict()
out.update(out2)
json.dump(out, open(H / "qcec_facts.json", "w"), indent=2, default=int); print(json.dumps(out2, indent=2, default=int))

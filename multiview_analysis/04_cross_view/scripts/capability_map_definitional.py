"""Definition-grounded representation-capability map.
Class per (metric, operator), derived from the v2 metric code and confirmed by the empirical component values:
  INVARIANT  : the score equals 1 for every effective mutant because no term of the metric can change (by construction)
  PARTIAL    : at least one term is invariant by construction for every mutant, the remaining terms can change
  CAPABLE    : no term is invariant by construction for this operator
Behavioural visibility (OBS-DEPENDENT) is reported separately: share of effective mutants whose ideal output is unchanged."""
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str([_p for _p in _pl.Path(__file__).resolve().parents if (_p / 'repo_paths.py').exists()][0]))
from repo_paths import REPO, ANALYSIS, DATA, ORIG, SRC_ORIG, EXTERNAL  # repository-relative locations
from pathlib import Path
import pandas as pd
PKG = Path(str(ANALYSIS)); O = PKG / "04_cross_view"
inv = pd.read_csv(O / "capability_map_empirical_invariance.csv").set_index("operator")
s1 = pd.read_csv(O / "capability_map_score_equals_1.csv").set_index("operator")
SIS = ["sis_d_gate", "sis_d_depth", "sis_d_cx", "sis_d_topo"]; CISS = ["ciss_d_edge", "ciss_d_node", "ciss_d_order", "ciss_d_inter", "ciss_d_usage"]
WHY = {("SIS", "gate_substitution"): "1q->1q replacement keeps gate count, depth, CX count and DAG shape",
       ("SIS", "gate_reorder"): "gate count and CX count are order-free",
       ("CISS", "gate_substitution"): "edge, interaction and usage terms ignore gate identity of 1q gates; only node features and order change",
       ("CISS", "gate_reorder"): "interaction and usage terms are multiset-based (order-free)",
       ("EJS", "*1q"): "only the set of 2q-coupled qubit pairs is compared",
       ("GSS", "gate_substitution"): "gate count, depth, CX count unchanged"}
rows = []
for op in inv.index:
    for m, comps, col in (("SIS", SIS, "SIS"), ("CISS", CISS, "IGS_main")):
        full = [c for c in comps if inv.loc[op, c] == 1.0]
        cls = "INVARIANT" if s1.loc[op, col] == 1.0 else ("PARTIAL" if full else "CAPABLE")
        rows.append({"metric": m, "operator": op, "class": cls, "terms_invariant_by_construction": "|".join(full),
                     "share_score_eq_1": s1.loc[op, col], "rationale": WHY.get((m, op), "")})
    for m, col in (("GSS", "GSD_baseline"), ("EJS", "EJS_baseline"), ("GES", "GES_baseline")):
        v = s1.loc[op, col]
        cls = "INVARIANT" if v == 1.0 else "CAPABLE"
        why = WHY.get((m, op), WHY[("EJS", "*1q")] if (m == "EJS" and v == 1.0) else "")
        rows.append({"metric": m, "operator": op, "class": cls, "terms_invariant_by_construction": "", "share_score_eq_1": v, "rationale": why})
df = pd.DataFrame(rows).merge(inv[["ideal_identical_rate"]].reset_index(), on="operator")
df.to_csv(O / "capability_map_definitional.csv", index=False)
print(df.pivot(index="operator", columns="metric", values="class"))

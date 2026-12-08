"""
Step 04 (cross-view): cross-view disagreement.
Canonical dataset: 04_cross_view/cross_view_P3.csv (one row per P3 pair: all pre-execution scores, B_ideal, B_sampled).
Direction A  (P3, n=2,028): pre-execution score >= tau while ideal output differs.
             Behavioural difference, primary: B_ideal < 0.95.  Sensitivity: any ideal difference (JSD_exact > 1e-7).
Direction B  (a) P4 semantics-preserving controls, raw-aligned scores (and original core scores for SIS/CISS);
             (b) P3 effective mutants whose ideal output is identical (naturally occurring behaviour-preserving edits).
tau = 0.95 is used here only as the manuscript's nominal operating point; Step 05 (matched operating points) does matched operating points.
Capability map: per operator, share of effective mutants for which each metric component is exactly 0
(invariant) using the v2 component definitions (component_values_P1.csv), next to definition-based reasoning.
"""
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str([_p for _p in _pl.Path(__file__).resolve().parents if (_p / 'repo_paths.py').exists()][0]))
from repo_paths import REPO, ANALYSIS, DATA, ORIG, SRC_ORIG, EXTERNAL  # repository-relative locations
import json
from pathlib import Path
import numpy as np, pandas as pd

PKG = Path(str(ANALYSIS)); OUT = PKG / "04_cross_view"; TAU = 0.95; EQ = 1e-7
CORPUS = Path(str(ORIG / 'full_metric_corpus.csv'))
GED = Path(str(ORIG / "ged_baseline_corpus.csv"))
METRICS = {"SIS": "SIS", "CISS": "IGS_main", "CISS_equal_weights": "IGS_equal_weights", "CISS_no_unitary": "IGS_no_unitary",
           "CISS_no_usage": "IGS_no_usage", "CISS_edge_only": "IGS_topology_only", "GSS": "GSD_baseline",
           "EJS": "EJS_baseline", "GES": "GES_baseline", "GED": "GED_baseline"}

pairs = pd.read_csv(PKG / "03_exact_behavior/exact_vs_sampled/exact_vs_sampled_pairs_with_derived.csv")
P1 = pd.read_csv(PKG / "02_populations/population_generated.tsv", sep="\t")
corp = pd.read_csv(CORPUS).rename(columns={"name": "reference_id", "anomaly": "operator"})
ged = pd.read_csv(GED).rename(columns={"name": "reference_id", "anomaly": "operator"})
x = pairs[pairs.in_P3][["mutant_id", "reference_id", "operator", "severity", "qubits", "gates", "size_category", "corpus_tag",
                         "B_ideal", "B_ideal_meas", "B_sampled", "JSD_exact", "TVD_exact", "ideal_identical", "ref_entropy_bits", "ref_support"]]
x = x.merge(corp.drop(columns=["size_category", "corpus_tag", "qubits", "gates", "OIS", "SIS", "IGS_main"]).merge(
    corp[["reference_id", "operator", "severity", "SIS", "IGS_main"]], on=["reference_id", "operator", "severity"]),
    on=["reference_id", "operator", "severity"], how="left", validate="1:1")
x = x.merge(ged[["reference_id", "operator", "severity", "GED_baseline"]], on=["reference_id", "operator", "severity"], how="left", validate="1:1")
x = x.merge(P1[["mutant_id", "algorithm_id"]], on="mutant_id")
# GED: the stored GED_baseline values reproduce for only part of the mutants (ISS-7); use the values recomputed on the
# fingerprint-verified mutants (07_robustness_and_baselines/scripts/compute_ged_baseline.py) when available, keep the stored ones.
_g = PKG / "07_robustness_and_baselines/ged_P3_recomputed.csv"
x["GED_stored"] = x.GED_baseline
if _g.exists():
    x = x.drop(columns="GED_baseline").merge(pd.read_csv(_g)[["mutant_id", "GED_recomputed"]].rename(columns={"GED_recomputed": "GED_baseline"}), on="mutant_id", how="left")
x.to_csv(OUT / "cross_view_P3.csv", index=False)
R = {"n": len(x), "GED_available": int(x.GED_baseline.notna().sum())}

beh = x.B_ideal < TAU; anydiff = ~x.ideal_identical
R["behaviour_different_B_ideal_lt_tau"] = int(beh.sum()); R["any_ideal_difference"] = int(anydiff.sum())
rows = []
for m, c in METRICS.items():
    v = x[c]; ok = v.notna()
    hid = (v >= TAU) & beh & ok; hid_any = (v >= TAU) & anydiff & ok
    rows.append({"metric": m, "n_scored": int(ok.sum()), "behaviour_different": int((beh & ok).sum()),
                 "hidden_n": int(hid.sum()), "hidden_rate": hid.sum() / (beh & ok).sum(),
                 "hidden_anydiff_n": int(hid_any.sum()), "hidden_anydiff_rate": hid_any.sum() / (anydiff & ok).sum(),
                 "refs_with_hidden": int(x.loc[hid, "reference_id"].nunique())})
dirA = pd.DataFrame(rows); dirA.to_csv(OUT / "directionA_by_metric.csv", index=False)
x["hid_SIS"] = (x.SIS >= TAU) & beh; x["hid_CISS"] = (x.IGS_main >= TAU) & beh; x["hid_both"] = x.hid_SIS & x.hid_CISS
x["hid_SIS_any"] = (x.SIS >= TAU) & anydiff; x["hid_CISS_any"] = (x.IGS_main >= TAU) & anydiff
def by(col):
    g = x.groupby(col, observed=True)
    t = pd.DataFrame({"n": g.size(), "behaviour_different": g.apply(lambda s: int((s.B_ideal < TAU).sum())),
                      "hidden_SIS": g.hid_SIS.sum(), "hidden_CISS": g.hid_CISS.sum(), "hidden_both": g.hid_both.sum(),
                      "hidden_SIS_anydiff": g.hid_SIS_any.sum(), "hidden_CISS_anydiff": g.hid_CISS_any.sum(),
                      "refs_hidden_SIS": g.apply(lambda s: s.loc[s.hid_SIS, "reference_id"].nunique()),
                      "refs_hidden_CISS": g.apply(lambda s: s.loc[s.hid_CISS, "reference_id"].nunique())})
    t["hidden_SIS_rate"] = t.hidden_SIS / t.behaviour_different; t["hidden_CISS_rate"] = t.hidden_CISS / t.behaviour_different
    return t
for col in ["operator", "severity", "size_category"]:
    by(col).to_csv(OUT / f"directionA_by_{col}.csv")
x["qubit_band"] = pd.cut(x.qubits, [0, 4, 7, 10, 14]); by("qubit_band").to_csv(OUT / "directionA_by_qubit_band.csv")
by(["operator", "severity"]).to_csv(OUT / "directionA_by_operator_severity.csv")
# circuit concentration of hidden cases
for m in ["SIS", "CISS"]:
    h = x[x[f"hid_{m}"]].groupby("reference_id").size().sort_values(ascending=False)
    cum = h.cumsum() / h.sum()
    R[f"hidden_{m}_total"] = int(h.sum()); R[f"hidden_{m}_refs"] = int(len(h))
    R[f"hidden_{m}_refs_for_50pct"] = int((cum < 0.5).sum() + 1) if len(h) else 0
    R[f"hidden_{m}_top5_refs"] = h.head(5).to_dict()
    R[f"hidden_{m}_by_operator"] = x[x[f"hid_{m}"]].operator.value_counts().to_dict()
x.groupby("reference_id")[["hid_SIS", "hid_CISS", "hid_both"]].sum().to_csv(OUT / "directionA_by_reference.csv")
# CISS recovers what SIS hides
R["SIS_hidden_recovered_by_CISS"] = int((x.hid_SIS & ~x.hid_CISS).sum()); R["CISS_hidden_not_SIS"] = int((x.hid_CISS & ~x.hid_SIS).sum())

# Direction B
P4 = pd.read_csv(PKG / "02_populations/population_semantics_controls.tsv", sep="\t")
cm = {"SIS": "raw_SIS", "CISS": "raw_IGS_main", "CISS_equal_weights": "raw_IGS_equal_weights", "CISS_no_unitary": "raw_IGS_no_unitary",
      "CISS_no_usage": "raw_IGS_no_usage", "CISS_edge_only": "raw_IGS_topology_only", "GSS": "raw_GSD", "EJS": "raw_EJS", "GES": "raw_GES"}
rb = []
for m, c in cm.items():
    rb.append({"metric": m, "population": "P4 controls (raw-aligned)", "n": len(P4), "flag_rate": float((P4[c] < TAU).mean()),
               "median_score": float(P4[c].median())})
for m, c in {"SIS": "orig_SIS_core", "CISS": "orig_CISS_core"}.items():
    rb.append({"metric": m, "population": "P4 controls (original unitary core)", "n": len(P4), "flag_rate": float((P4[c] < TAU).mean()),
               "median_score": float(P4[c].median())})
nat = x[x.ideal_identical]
for m, c in METRICS.items():
    v = nat[c].dropna()
    rb.append({"metric": m, "population": "P3 effective mutants with identical ideal output", "n": len(v),
               "flag_rate": float((v < TAU).mean()), "median_score": float(v.median())})
dirB = pd.DataFrame(rb); dirB.to_csv(OUT / "directionB_flag_rates.csv", index=False)
P4.groupby("control_type")[[c for c in cm.values()]].apply(lambda g: (g < TAU).mean()).to_csv(OUT / "directionB_controls_by_type.csv")
nat.groupby("operator")[[c for c in METRICS.values()]].apply(lambda g: (g < TAU).mean()).assign(n=nat.groupby("operator").size()).to_csv(
    OUT / "directionB_natural_by_operator.csv")
R["natural_behaviour_preserving_n"] = len(nat); R["natural_by_operator"] = nat.operator.value_counts().to_dict()

# Capability map
comp = pd.read_csv(OUT / "component_values_P1.csv")
R["components_recomposed_ok"] = int(comp.recomposed_ok.sum()); R["components_rows"] = len(comp)
cmp = comp.merge(P1[["mutant_id", "operator", "mutation_status", "ois_compatible"]], on="mutant_id")
cmp = cmp[cmp.mutation_status == "EFFECTIVE"]
cols = ["sis_d_gate", "sis_d_depth", "sis_d_cx", "sis_d_topo", "ciss_d_edge", "ciss_d_node", "ciss_d_order", "ciss_d_inter", "ciss_d_usage"]
inv = cmp.groupby("operator")[cols].apply(lambda g: (g.abs() < 1e-12).mean()).round(3)
inv["n"] = cmp.groupby("operator").size()
vis = x.groupby("operator").agg(ideal_identical_rate=("ideal_identical", "mean"), B_ideal_median=("B_ideal", "median"))
inv = inv.join(vis); inv.to_csv(OUT / "capability_map_empirical_invariance.csv")
# EJS/GES/GSS invariance by operator (score exactly 1)
x.groupby("operator")[["GSD_baseline", "EJS_baseline", "GES_baseline", "SIS", "IGS_main"]].apply(lambda g: (g >= 1 - 1e-12).mean()).round(3).to_csv(
    OUT / "capability_map_score_equals_1.csv")
json.dump(R, open(OUT / "cross_view_summary.json", "w"), indent=2, default=str)
print(json.dumps(R, indent=2, default=str)); print(dirA.round(3).to_string()); print(dirB.round(3).to_string()); print(inv.to_string())
print(by("operator").round(3).to_string())

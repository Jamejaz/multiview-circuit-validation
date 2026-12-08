"""
Step 07 (robustness and baselines): representation robustness. No metric is modified or tuned; existing variants are compared as they are.
 (1) Variant table on P3/P4: hidden rate and control flag rate at nominal 0.95, AUC vs controls, matched sensitivity
     at 5%/10% control flag rate (Step 05 (matched operating points) full-data), Spearman with B_ideal.
 (2) Detection vs ranking: global Spearman(score, B_ideal) over P3; within-reference Spearman (references with >= 6
     mutants and non-constant values), cluster-bootstrap CI (2,000 reference resamples, rng 20261002); prioritisation:
     share of severe deviations (B_ideal < 0.5) found in the lowest-scoring 20% of mutants vs 20% expected at random.
 (3) Mutation-seed robustness from the existing ten-seed study (seed_case_level_results.csv; its CISS is the
     main_metric implementation and its behavioural view is sampled OIS_sim, as in that study).
 (4) Scale: pre-execution response by size category over P2 (all 133 references; no behavioural view > 14 qubits).
 (5) Runtime: existing measurements only (no new timing).
"""
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str([_p for _p in _pl.Path(__file__).resolve().parents if (_p / 'repo_paths.py').exists()][0]))
from repo_paths import REPO, ANALYSIS, DATA, ORIG, SRC_ORIG, EXTERNAL  # repository-relative locations
import json
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr

PKG = Path(str(ANALYSIS)); OUT = PKG / "07_robustness_and_baselines"; OUT.mkdir(exist_ok=True); TAU = 0.95
x = pd.read_csv(PKG / "04_cross_view/cross_view_P3.csv")
A = pd.read_csv(PKG / "04_cross_view/directionA_by_metric.csv").set_index("metric")
Bf = pd.read_csv(PKG / "04_cross_view/directionB_flag_rates.csv")
F = pd.read_csv(PKG / "05_matched_operating_points/full_data_operating_points.csv")
roc = pd.read_csv(PKG / "05_matched_operating_points/roc_auc.csv").set_index("metric")
MUT = {"SIS": "SIS", "CISS": "IGS_main", "CISS_equal_weights": "IGS_equal_weights", "CISS_no_unitary": "IGS_no_unitary",
       "CISS_no_usage": "IGS_no_usage", "CISS_edge_only": "IGS_topology_only", "GSS": "GSD_baseline", "EJS": "EJS_baseline",
       "GES": "GES_baseline", "GED": "GED_baseline"}
rng = np.random.default_rng(20261002)
rows = []
for m, c in MUT.items():
    r = {"metric": m, "hidden_rate_0.95": A.loc[m, "hidden_rate"]}
    b = Bf[(Bf.metric == m) & (Bf.population == "P4 controls (raw-aligned)")]
    r["control_flag_rate_0.95"] = float(b.flag_rate.iloc[0]) if len(b) else np.nan
    for a in (5, 10):
        f = F[(F.metric == m) & (F.operating_point == f"control_flag_{a}pct")]
        r[f"matched_sensitivity_{a}pct"] = float(f.sensitivity.iloc[0]) if len(f) else np.nan
    r["AUC_vs_controls"] = roc.AUC_vs_controls.get(m, np.nan)
    r["spearman_global"] = spearmanr(x[c], x.B_ideal, nan_policy="omit")[0]
    # within-reference Spearman
    per = []
    for ref, g in x.groupby("reference_id"):
        if len(g) >= 6 and g[c].nunique() > 1 and g.B_ideal.nunique() > 1:
            per.append((ref, spearmanr(g[c], g.B_ideal)[0]))
    per = pd.DataFrame(per, columns=["ref", "rho"]).dropna()
    r["spearman_within_ref_mean"] = per.rho.mean(); r["refs_used"] = len(per)
    bs = [per.rho.values[rng.integers(0, len(per), len(per))].mean() for _ in range(2000)]
    r["within_ref_ci_low"], r["within_ref_ci_high"] = np.quantile(bs, [0.025, 0.975])
    # prioritisation: lowest-scoring 20% vs random 20%
    sev = x.B_ideal < 0.5; k = int(round(0.2 * len(x)))
    order = x[c].rank(method="first").values <= k
    r["severe_captured_in_lowest20pct"] = float(sev[order].sum() / sev.sum()); r["random_expectation"] = 0.2
    rows.append(r)
V = pd.DataFrame(rows); V.to_csv(OUT / "representation_variants.csv", index=False)

# (3) ten seeds
sd = pd.read_csv(str(ORIG / "seed_case_level_results.csv"))
o = sd[sd.ois_eligible & sd.OIS_sim.notna()].copy(); o["beh"] = o.OIS_sim < TAU
seed = o.groupby("mutation_seed").apply(lambda g: pd.Series({
    "n": len(g), "beh_rate": g.beh.mean(), "cov_SIS": ((g.SIS < TAU) & g.beh).sum() / g.beh.sum(),
    "cov_CISS": ((g.CISS < TAU) & g.beh).sum() / g.beh.sum(),
    "hidden_SIS_n": int(((g.SIS >= TAU) & g.beh).sum()), "recovery": ((g.CISS < TAU) & (g.SIS >= TAU) & g.beh).sum() / max(1, ((g.SIS >= TAU) & g.beh).sum()),
    "subst_hidden_SIS_rate": ((g.SIS >= TAU) & g.beh & (g.anomaly == "gate_substitution")).sum() / max(1, (g.beh & (g.anomaly == "gate_substitution")).sum()),
    "subst_hidden_CISS_rate": ((g.CISS >= TAU) & g.beh & (g.anomaly == "gate_substitution")).sum() / max(1, (g.beh & (g.anomaly == "gate_substitution")).sum()),
    "spearman_SIS_OIS": spearmanr(g.SIS, g.OIS_sim)[0], "spearman_CISS_OIS": spearmanr(g.CISS, g.OIS_sim)[0]}))
seed.to_csv(OUT / "ten_seed_summary.csv")
# identical circuits in the ten-seed data (mutant signature equal to reference)
# (4) scale on P2
P1 = pd.read_csv(PKG / "02_populations/population_generated.tsv", sep="\t")
corp = pd.read_csv(str(ORIG / 'full_metric_corpus.csv')).rename(
    columns={"name": "reference_id", "anomaly": "operator"})
p2 = P1[P1.mutation_status == "EFFECTIVE"].merge(corp[["reference_id", "operator", "severity", "SIS", "IGS_main"]], on=["reference_id", "operator", "severity"])
p2["qubit_band"] = pd.cut(p2.qubits, [0, 5, 14, 20, 40], labels=["<=5", "6-14", "15-20", "21-40"])
scale = p2.groupby(["qubit_band", "operator"], observed=True).agg(n=("SIS", "size"), SIS_flag=("SIS", lambda s: (s < TAU).mean()),
                                                                  CISS_flag=("IGS_main", lambda s: (s < TAU).mean()),
                                                                  SIS_median=("SIS", "median"), CISS_median=("IGS_main", "median"))
scale.to_csv(OUT / "scale_preexecution_by_size.csv")
scale2 = p2.groupby("qubit_band", observed=True).agg(n=("SIS", "size"), refs=("reference_id", "nunique"), SIS_flag=("SIS", lambda s: (s < TAU).mean()),
                                                      CISS_flag=("IGS_main", lambda s: (s < TAU).mean()))
scale2.to_csv(OUT / "scale_preexecution_overall.csv")
# (5) runtime (existing)
ged = pd.read_csv(str(ORIG / "ged_baseline_corpus.csv"))
rt = {"ten_seed_SIS_time_ms_median": float(sd.SIS_time_sec.median() * 1000), "ten_seed_CISS_time_ms_median": float(sd.CISS_time_sec.median() * 1000),
      "ten_seed_OIS_time_ms_median": float(sd.OIS_time_sec.median() * 1000) if "OIS_time_sec" in sd else None,
      "GED_ms_median": float(ged.GED_runtime_ms.median()), "GES_ms_median": float(ged.GES_runtime_ms.median()),
      "GED_ms_max": float(ged.GED_runtime_ms.max())}
json.dump(rt, open(OUT / "runtime_existing.json", "w"), indent=2)
pd.set_option("display.width", 250)
print(V.round(3).to_string()); print(seed.round(3).to_string()); print(seed.describe().loc[["min", "max"]].round(3).to_string()); print(scale2.round(3)); print(rt)

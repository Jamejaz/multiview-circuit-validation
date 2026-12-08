"""
Step 05 (matched operating points): operating-characteristic analysis. RULE FIXED BEFORE ANY EVALUATION OUTPUT WAS INSPECTED.

Metrics: SIS and CISS (primary); CISS ablations and GSS/EJS/GES (secondary, same rule). A mutant/control is FLAGGED
when score < threshold (lower similarity = more change), as in the manuscript.
Negatives for calibration: P4 semantics-preserving controls, raw-aligned scores (decision A2; original-core scores
as sensitivity for SIS/CISS). Positives for evaluation: P3 mutants with B_ideal < 0.95 (primary) or any ideal
difference (secondary).
Leakage-safe split: ALGORITHM level (reference + its _transpiled twin). 500 random 50/50 partitions of the 44 P3
algorithms (numpy default_rng(20260928)). Calibration algorithms supply controls only; evaluation algorithms supply
controls (achieved flag rate) and P3 mutants (sensitivity).
Threshold for target control flag rate alpha in {1, 5, 10, 20}%: sort calibration control scores s(1)<=...<=s(n);
t = s(k) with k = floor(alpha*n)+1; flag iff score < t, so at most floor(alpha*n) calibration controls are flagged
(ties resolved conservatively). No mutant outcome enters threshold selection.
Reported per split and summarised by median and 2.5-97.5 percentiles across splits (split variability; the
cluster-bootstrap CIs are Step 06 (circuit-level uncertainty)). Also: full-data thresholds (descriptive), nominal tau = 0.95, ROC AUC.
"""
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str([_p for _p in _pl.Path(__file__).resolve().parents if (_p / 'repo_paths.py').exists()][0]))
from repo_paths import REPO, ANALYSIS, DATA, ORIG, SRC_ORIG, EXTERNAL  # repository-relative locations
import json
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score, roc_curve

PKG = Path(str(ANALYSIS)); OUT = PKG / "05_matched_operating_points"; OUT.mkdir(exist_ok=True)
ALPHAS = [0.01, 0.05, 0.10, 0.20]; NSPLIT = 500; TAU = 0.95
x = pd.read_csv(PKG / "04_cross_view/cross_view_P3.csv")
P4 = pd.read_csv(PKG / "02_populations/population_semantics_controls.tsv", sep="\t")
P4["algorithm_id"] = P4.reference_id.str.replace("_transpiled", "").str[:-5]
_gc = PKG / "07_robustness_and_baselines/ged_controls_raw_aligned.csv"
if _gc.exists():
    P4 = P4.merge(pd.read_csv(_gc), on="control_id", how="left")
MUT = {"SIS": "SIS", "CISS": "IGS_main", "CISS_equal_weights": "IGS_equal_weights", "CISS_no_unitary": "IGS_no_unitary",
       "CISS_no_usage": "IGS_no_usage", "CISS_edge_only": "IGS_topology_only", "GSS": "GSD_baseline", "EJS": "EJS_baseline", "GES": "GES_baseline"}
if "GED_baseline" in x: MUT["GED"] = "GED_baseline"
CTL = {"SIS": "raw_SIS", "CISS": "raw_IGS_main", "CISS_equal_weights": "raw_IGS_equal_weights", "CISS_no_unitary": "raw_IGS_no_unitary",
       "CISS_no_usage": "raw_IGS_no_usage", "CISS_edge_only": "raw_IGS_topology_only", "GSS": "raw_GSD", "EJS": "raw_EJS", "GES": "raw_GES"}
if "raw_GED" in P4: CTL["GED"] = "raw_GED"
else: MUT.pop("GED", None)
CTL_CORE = {"SIS": "orig_SIS_core", "CISS": "orig_CISS_core"}

def thr(scores, a):
    s = np.sort(scores); k = int(np.floor(a * len(s)))
    return s[k] if k < len(s) else np.inf

pos = x[x.B_ideal < TAU]; posany = x[~x.ideal_identical]
algos = np.array(sorted(x.algorithm_id.unique()))
rng = np.random.default_rng(20260928)
rows = []
for sp in range(NSPLIT):
    perm = rng.permutation(algos); cal = set(perm[:len(algos) // 2]); ev = set(perm[len(algos) // 2:])
    c_cal = P4[P4.algorithm_id.isin(cal)]; c_ev = P4[P4.algorithm_id.isin(ev)]
    p_ev = pos[pos.algorithm_id.isin(ev)]; pa_ev = posany[posany.algorithm_id.isin(ev)]
    for variant, ctl in [("raw_aligned", CTL), ("original_core", CTL_CORE)]:
        for m, cc in ctl.items():
            for a in ALPHAS:
                t = thr(c_cal[cc].values, a)
                r = {"split": sp, "controls": variant, "metric": m, "alpha": a, "threshold": t,
                     "cal_controls": len(c_cal), "cal_flag_rate": float((c_cal[cc] < t).mean()),
                     "eval_controls": len(c_ev), "eval_flag_rate": float((c_ev[cc] < t).mean()) if len(c_ev) else np.nan,
                     "eval_pos": len(p_ev), "sensitivity": float((p_ev[MUT[m]] < t).mean()),
                     "sensitivity_anydiff": float((pa_ev[MUT[m]] < t).mean())}
                if variant == "raw_aligned" and m in ("SIS", "CISS"):
                    for op, g in p_ev.groupby("operator"):
                        r[f"sens_{op}"] = float((g[MUT[m]] < t).mean())
                rows.append(r)
S = pd.DataFrame(rows); S.to_csv(OUT / "matched_operating_points_splits.csv", index=False)
q = lambda s: pd.Series({"median": s.median(), "p2.5": s.quantile(0.025), "p97.5": s.quantile(0.975)})
summ = S.groupby(["controls", "metric", "alpha"])[["threshold", "eval_flag_rate", "sensitivity", "sensitivity_anydiff"]].agg(
    ["median", lambda s: s.quantile(0.025), lambda s: s.quantile(0.975)])
summ.columns = [f"{a}_{b}".replace("<lambda_0>", "p2.5").replace("<lambda_1>", "p97.5") for a, b in summ.columns]
summ.to_csv(OUT / "matched_operating_points_summary.csv")
# paired CISS - SIS per split
w = S[S.controls == "raw_aligned"].pivot_table(index=["split", "alpha"], columns="metric", values="sensitivity")
diff = (w["CISS"] - w["SIS"]).groupby("alpha").apply(q).unstack(); diff["share_splits_CISS_gt_SIS"] = (w["CISS"] > w["SIS"]).groupby("alpha").mean()
diff["share_splits_equal"] = (w["CISS"] == w["SIS"]).groupby("alpha").mean(); diff.to_csv(OUT / "matched_CISS_minus_SIS.csv")
opcols = [c for c in S.columns if c.startswith("sens_")]
ops = S[(S.controls == "raw_aligned") & S.metric.isin(["SIS", "CISS"])].groupby(["metric", "alpha"])[opcols].median().T
ops.to_csv(OUT / "matched_operator_sensitivity_median.csv")
# full-data thresholds (descriptive, no split)
full = []
for m, cc in CTL.items():
    for a in ALPHAS + [None]:
        t = TAU if a is None else thr(P4[cc].values, a)
        full.append({"metric": m, "operating_point": "nominal_0.95" if a is None else f"control_flag_{int(a*100)}pct", "threshold": t,
                     "control_flag_rate": float((P4[cc] < t).mean()), "sensitivity": float((pos[MUT[m]] < t).mean()),
                     "sensitivity_anydiff": float((posany[MUT[m]] < t).mean()),
                     "natural_identical_flag_rate": float((x[x.ideal_identical][MUT[m]] < t).mean())})
F = pd.DataFrame(full); F.to_csv(OUT / "full_data_operating_points.csv", index=False)
# ROC: positives P3 B_ideal<0.95 vs negatives P4 controls (lower score = positive)
roc = []
for m in MUT:
    yv = np.r_[np.ones(len(pos)), np.zeros(len(P4))]; sv = -np.r_[pos[MUT[m]].values, P4[CTL[m]].values]
    ok = ~np.isnan(sv)
    auc = roc_auc_score(yv[ok], sv[ok])
    nat = x[x.ideal_identical]; yv2 = np.r_[np.ones(len(pos)), np.zeros(len(nat))]; sv2 = -np.r_[pos[MUT[m]].values, nat[MUT[m]].values]
    roc.append({"metric": m, "AUC_vs_controls": auc, "AUC_vs_natural_identical": roc_auc_score(yv2, sv2)})
    fpr, tpr, th = roc_curve(yv[ok], sv[ok]); pd.DataFrame({"fpr": fpr, "tpr": tpr, "threshold": -th}).to_csv(OUT / f"roc_{m}.csv", index=False)
pd.DataFrame(roc).to_csv(OUT / "roc_auc.csv", index=False)
# Gate check: thresholds are functions of calibration controls only
gate = {"threshold_inputs": "calibration-split P4 control scores only", "n_splits": NSPLIT, "rng_seed": 20260928,
        "split_unit": "algorithm (reference + _transpiled twin)", "n_algorithms": int(len(algos)),
        "controls_algorithms": int(P4.algorithm_id.nunique()),
        "max_cal_flag_rate_minus_alpha": float((S.cal_flag_rate - S.alpha).max())}
json.dump(gate, open(OUT / "matched_operating_points_check.json", "w"), indent=2)
print(json.dumps(gate, indent=2)); print(F.round(3).to_string()); print(diff.round(3)); print(pd.DataFrame(roc).round(3))
print(summ.xs("raw_aligned").loc[["SIS", "CISS"]].round(3).to_string())
print(ops.round(3).to_string())

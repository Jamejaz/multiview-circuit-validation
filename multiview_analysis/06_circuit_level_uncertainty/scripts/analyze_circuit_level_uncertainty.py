"""
Step 06 (circuit-level uncertainty): circuit-level uncertainty. Reference-circuit cluster bootstrap, 5,000 resamples (rng 20260929):
references (and, as a more conservative second level, algorithms = reference + _transpiled twin) are drawn with
replacement and ALL their mutants/controls are kept. Ratio quantities are recomputed as ratio-of-sums in each
resample; percentile 95% intervals. Pair-level Wilson intervals (which wrongly assume independent pairs) are shown
next to them for contrast only.
Quantities (P3, primary behavioural construct B_ideal < 0.95; the manuscript's sampled construct also reported):
  coverage(M)          = P(M < 0.95 | behaviour differs)          M in {SIS, CISS}
  coverage difference  = coverage(CISS) - coverage(SIS)
  blind-spot recovery  = P(CISS < 0.95 | SIS >= 0.95, behaviour differs)
  control flag rate(M) = P(M < 0.95 | P4 control)  (raw-aligned and original core)
  matched sensitivity  = coverage at the threshold giving a 5% / 10% control flag rate, threshold RE-ESTIMATED inside
                         every resample from the resampled controls (propagates calibration uncertainty)
  operator coverage    = per operator, reported only when >= 10 references contribute behaviour-different mutants
"""
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str([_p for _p in _pl.Path(__file__).resolve().parents if (_p / 'repo_paths.py').exists()][0]))
from repo_paths import REPO, ANALYSIS, DATA, ORIG, SRC_ORIG, EXTERNAL  # repository-relative locations
import json
from pathlib import Path
import numpy as np, pandas as pd
from statsmodels.stats.proportion import proportion_confint

PKG = Path(str(ANALYSIS)); OUT = PKG / "06_circuit_level_uncertainty"; OUT.mkdir(exist_ok=True)
B = 5000; TAU = 0.95
x = pd.read_csv(PKG / "04_cross_view/cross_view_P3.csv")
P4 = pd.read_csv(PKG / "02_populations/population_semantics_controls.tsv", sep="\t")
P4["algorithm_id"] = P4.reference_id.str.replace("_transpiled", "").str[:-5]
x["beh"] = x.B_ideal < TAU; x["beh_s"] = x.B_sampled < TAU
x["fS"] = x.SIS < TAU; x["fC"] = x.IGS_main < TAU

def ratio_items(df, key):
    """per-cluster numerator/denominator arrays for each quantity"""
    g = df.groupby(key)
    q = {}
    for lab, bcol in [("ideal", "beh"), ("sampled", "beh_s")]:
        q[f"coverage_SIS_{lab}"] = (g.apply(lambda s: (s.fS & s[bcol]).sum()), g[bcol].sum())
        q[f"coverage_CISS_{lab}"] = (g.apply(lambda s: (s.fC & s[bcol]).sum()), g[bcol].sum())
        q[f"recovery_{lab}"] = (g.apply(lambda s: (s.fC & ~s.fS & s[bcol]).sum()), g.apply(lambda s: (~s.fS & s[bcol]).sum()))
        q[f"hidden_both_{lab}"] = (g.apply(lambda s: (~s.fC & ~s.fS & s[bcol]).sum()), g[bcol].sum())
    for op, sub in df.groupby("operator"):
        gg = sub.groupby(key)
        num_s = gg.apply(lambda s: (s.fS & s.beh).sum()); num_c = gg.apply(lambda s: (s.fC & s.beh).sum()); den = gg.beh.sum()
        q[f"op_{op}_coverage_SIS"] = (num_s, den); q[f"op_{op}_coverage_CISS"] = (num_c, den)
    return q

def boot(df, ctl, key, seed):
    rng = np.random.default_rng(seed)
    clusters = np.array(sorted(df[key].unique()))
    q = ratio_items(df, key)
    q = {k: (n.reindex(clusters, fill_value=0).values.astype(float), d.reindex(clusters, fill_value=0).values.astype(float)) for k, (n, d) in q.items()}
    cg = ctl.groupby(key)
    cq = {"ctl_flag_SIS_raw": cg.raw_SIS.apply(lambda s: (s < TAU).sum()), "ctl_flag_CISS_raw": cg.raw_IGS_main.apply(lambda s: (s < TAU).sum()),
          "ctl_flag_SIS_core": cg.orig_SIS_core.apply(lambda s: (s < TAU).sum()), "ctl_flag_CISS_core": cg.orig_CISS_core.apply(lambda s: (s < TAU).sum())}
    cn = cg.size().reindex(clusters, fill_value=0).values.astype(float)
    cq = {k: v.reindex(clusters, fill_value=0).values.astype(float) for k, v in cq.items()}
    # data for matched thresholds
    ctl_by = {c: ctl[ctl[key] == c] for c in clusters}; pos_by = {c: df[(df[key] == c) & df.beh] for c in clusters}
    point = {k: n.sum() / d.sum() for k, (n, d) in q.items()}
    point.update({k: v.sum() / cn.sum() for k, v in cq.items()})
    res = {k: [] for k in list(q) + list(cq) + ["coverage_diff_ideal", "coverage_diff_sampled"] +
           [f"matched{a}_{m}" for a in (5, 10) for m in ("SIS", "CISS", "diff")]}
    for b in range(B):
        w = rng.multinomial(len(clusters), np.full(len(clusters), 1 / len(clusters))).astype(float)
        for k, (n, d) in q.items():
            den = (w * d).sum(); res[k].append((w * n).sum() / den if den > 0 else np.nan)
        for k, v in cq.items():
            res[k].append((w * v).sum() / (w * cn).sum())
        res["coverage_diff_ideal"].append(res["coverage_CISS_ideal"][-1] - res["coverage_SIS_ideal"][-1])
        res["coverage_diff_sampled"].append(res["coverage_CISS_sampled"][-1] - res["coverage_SIS_sampled"][-1])
        if b < 2000:                                   # matched thresholds: 2,000 resamples (costlier)
            idx = np.repeat(clusters, w.astype(int))
            C = pd.concat([ctl_by[c] for c in idx]) if len(idx) else ctl.iloc[:0]
            Pp = pd.concat([pos_by[c] for c in idx])
            for a in (5, 10):
                vals = {}
                for m, cc, mc in (("SIS", "raw_SIS", "SIS"), ("CISS", "raw_IGS_main", "IGS_main")):
                    s = np.sort(C[cc].values); t = s[int(np.floor(a / 100 * len(s)))] if len(s) else np.nan
                    vals[m] = float((Pp[mc] < t).mean()) if len(Pp) else np.nan
                res[f"matched{a}_SIS"].append(vals["SIS"]); res[f"matched{a}_CISS"].append(vals["CISS"])
                res[f"matched{a}_diff"].append(vals["CISS"] - vals["SIS"])
    point["coverage_diff_ideal"] = point["coverage_CISS_ideal"] - point["coverage_SIS_ideal"]
    point["coverage_diff_sampled"] = point["coverage_CISS_sampled"] - point["coverage_SIS_sampled"]
    out = []
    for k, v in res.items():
        v = np.array(v, float); v = v[~np.isnan(v)]
        out.append({"quantity": k, "level": key, "n_clusters": len(clusters), "point": point.get(k, np.nan),
                    "boot_mean": v.mean() if len(v) else np.nan, "ci_low": np.quantile(v, 0.025) if len(v) else np.nan,
                    "ci_high": np.quantile(v, 0.975) if len(v) else np.nan, "n_resamples": len(v)})
    return pd.DataFrame(out)

x["algorithm_id"] = x.algorithm_id
ctl = P4.copy()
r1 = boot(x, ctl, "reference_id", 20260929); r2 = boot(x, ctl, "algorithm_id", 20260930)
R = pd.concat([r1, r2])
# matched-threshold point estimates (full data)
for a in (5, 10):
    for m, cc, mc in (("SIS", "raw_SIS", "SIS"), ("CISS", "raw_IGS_main", "IGS_main")):
        s = np.sort(P4[cc].values); t = s[int(np.floor(a / 100 * len(s)))]
        R.loc[R.quantity == f"matched{a}_{m}", "point"] = float((x[x.beh][mc] < t).mean())
    R.loc[R.quantity == f"matched{a}_diff", "point"] = (R.loc[(R.quantity == f"matched{a}_CISS") & (R.level == "reference_id"), "point"].values[0]
                                                       - R.loc[(R.quantity == f"matched{a}_SIS") & (R.level == "reference_id"), "point"].values[0])
# operator rows: keep only operators with >= 10 contributing references
contrib = x[x.beh].groupby("operator").reference_id.nunique()
R["contributing_refs"] = R.quantity.map(lambda k: contrib.get(k.split("_coverage")[0][3:], np.nan) if k.startswith("op_") else np.nan)
# naive pair-level Wilson for the main proportions
def wilson(k, n):
    lo, hi = proportion_confint(k, n, method="wilson"); return lo, hi
naive = {}
for lab, bcol in [("ideal", "beh"), ("sampled", "beh_s")]:
    for m, f in (("SIS", "fS"), ("CISS", "fC")):
        k = int((x[f] & x[bcol]).sum()); n = int(x[bcol].sum()); naive[f"coverage_{m}_{lab}"] = (k, n, *wilson(k, n))
    k = int((x.fC & ~x.fS & x[bcol]).sum()); n = int((~x.fS & x[bcol]).sum()); naive[f"recovery_{lab}"] = (k, n, *wilson(k, n))
for m, c in (("SIS", "raw_SIS"), ("CISS", "raw_IGS_main")):
    k = int((P4[c] < TAU).sum()); naive[f"ctl_flag_{m}_raw"] = (k, len(P4), *wilson(k, len(P4)))
R["pair_level_k"] = R.quantity.map(lambda k: naive.get(k, (np.nan,) * 4)[0]); R["pair_level_n"] = R.quantity.map(lambda k: naive.get(k, (np.nan,) * 4)[1])
R["naive_wilson_low"] = R.quantity.map(lambda k: naive.get(k, (np.nan,) * 4)[2]); R["naive_wilson_high"] = R.quantity.map(lambda k: naive.get(k, (np.nan,) * 4)[3])
R.to_csv(OUT / "cluster_bootstrap_results.csv", index=False)
# circuit heterogeneity: per-reference coverage distribution
per = x[x.beh].groupby("reference_id").agg(n=("beh", "size"), cov_SIS=("fS", "mean"), cov_CISS=("fC", "mean"))
per.to_csv(OUT / "per_reference_coverage.csv")
het = {"refs": len(per), "cov_SIS_per_ref_quartiles": per.cov_SIS.quantile([0, .25, .5, .75, 1]).round(3).to_dict(),
       "cov_CISS_per_ref_quartiles": per.cov_CISS.quantile([0, .25, .5, .75, 1]).round(3).to_dict(),
       "refs_CISS_cov_lt_SIS": int((per.cov_CISS < per.cov_SIS).sum()), "refs_CISS_cov_eq_SIS": int((per.cov_CISS == per.cov_SIS).sum())}
json.dump(het, open(OUT / "heterogeneity.json", "w"), indent=2, default=str)
pd.set_option("display.width", 250)
print(R[~R.quantity.str.startswith("op_")].round(4).to_string()); print(R[R.quantity.str.startswith("op_") & (R.level == "reference_id")].round(3).to_string()); print(het)

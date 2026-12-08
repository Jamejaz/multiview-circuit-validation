"""
Step 03 (exact behavior) analysis: ideal output behaviour (B_ideal) vs stored finite-shot observation (B_sampled, 1024 shots).
Population: P3 (02_populations/population_exact_behavior.tsv). Unchanged OIS rows (P3_legacy minus P3) are reported
separately as an empirical finite-shot null, never mixed into P3 statistics.
Threshold classifications are derived fields only (tau = 0.95 nominal, as in the manuscript).
Exact-equality tolerance: JSD_exact <= 1e-7 (engine precision ~1e-15; tolerance chosen far above numerical noise and
far below any sampled resolution) -> "ideal-output-identical".
"""
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str([_p for _p in _pl.Path(__file__).resolve().parents if (_p / 'repo_paths.py').exists()][0]))
from repo_paths import REPO, ANALYSIS, DATA, ORIG, SRC_ORIG, EXTERNAL  # repository-relative locations
import json
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr, pearsonr

PKG = Path(str(ANALYSIS))
OUT = PKG / "03_exact_behavior" / "exact_vs_sampled"; OUT.mkdir(exist_ok=True)
TAU = 0.95; EQ = 1e-7
pairs = pd.read_csv(PKG / "03_exact_behavior/exact_distributions/exact_pairs.csv")
P3 = pd.read_csv(PKG / "02_populations/population_exact_behavior.tsv", sep="\t")
pairs["in_P3"] = pairs.mutant_id.isin(P3.mutant_id)
pairs["ideal_identical"] = pairs.JSD_exact <= EQ
pairs["ideal_identical_meas"] = pairs.JSD_exact_meas <= EQ
pairs["flag_ideal"] = pairs.B_ideal < TAU
pairs["flag_sampled"] = pairs.B_sampled < TAU
pairs["dist_to_tau_ideal"] = pairs.B_ideal - TAU
pairs.to_csv(OUT / "exact_vs_sampled_pairs_with_derived.csv", index=False)
d = pairs[pairs.in_P3]; null = pairs[~pairs.in_P3]
R = {}
R["n_P3"] = len(d); R["n_refs"] = int(d.reference_id.nunique())
R["B_ideal_describe"] = d.B_ideal.describe().round(6).to_dict()
R["ideal_identical_n"] = int(d.ideal_identical.sum()); R["ideal_identical_meas_n"] = int(d.ideal_identical_meas.sum())
R["joint_vs_meas_identical_disagree"] = int((d.ideal_identical != d.ideal_identical_meas).sum())
R["pearson_ideal_sampled"] = pearsonr(d.B_ideal, d.B_sampled)[0]
R["spearman_ideal_sampled"] = spearmanr(d.B_ideal, d.B_sampled)[0]
R["abs_diff_describe"] = d.abs_diff.describe().round(6).to_dict()
R["mean_signed_sampled_minus_ideal"] = float((d.B_sampled - d.B_ideal).mean())
ct = pd.crosstab(d.flag_ideal, d.flag_sampled); R["flag_crosstab_ideal_rows_sampled_cols"] = ct.to_dict()
R["flag_disagree_n"] = int((d.flag_ideal != d.flag_sampled).sum())
R["flag_sampled_only_n"] = int((~d.flag_ideal & d.flag_sampled).sum())
R["flag_ideal_only_n"] = int((d.flag_ideal & ~d.flag_sampled).sum())
R["ideal_identical_but_sampled_flag_n"] = int((d.ideal_identical & d.flag_sampled).sum())
R["flag_rate_ideal"] = float(d.flag_ideal.mean()); R["flag_rate_sampled"] = float(d.flag_sampled.mean())
# unchanged rows: finite-shot null
R["unchanged_rows_in_OIS_scope"] = len(null)
R["unchanged_B_ideal_max_JSD"] = float(null.JSD_exact.max()) if len(null) else None
R["unchanged_B_sampled_below_tau"] = int((null.B_sampled < TAU).sum())
# distance to threshold
bins = [-1, -0.2, -0.1, -0.05, -0.02, 0, 0.02, 0.05, 1.01]
d = d.assign(dist_bin=pd.cut(d.dist_to_tau_ideal, bins))
tb = d.groupby("dist_bin", observed=True).agg(n=("mutant_id", "size"), disagree=("flag_ideal", lambda s: int((s != d.loc[s.index, "flag_sampled"]).sum())),
                                              mean_abs_diff=("abs_diff", "mean"))
tb["disagree_rate"] = tb.disagree / tb.n; tb.to_csv(OUT / "exact_vs_sampled_by_distance_to_tau.csv")
def grp(col):
    g = d.groupby(col, observed=True).agg(n=("mutant_id", "size"), refs=("reference_id", "nunique"),
                           ideal_identical=("ideal_identical", "sum"), flag_ideal=("flag_ideal", "mean"), flag_sampled=("flag_sampled", "mean"),
                           B_ideal_median=("B_ideal", "median"), mean_abs_diff=("abs_diff", "mean"),
                           disagree=("flag_ideal", lambda s: float((s != d.loc[s.index, "flag_sampled"]).mean())))
    g["ideal_identical_rate"] = g.ideal_identical / g.n
    return g
for col in ["operator", "severity", "size_category"]:
    grp(col).to_csv(OUT / f"exact_vs_sampled_by_{col}.csv")
d["qubit_band"] = pd.cut(d.qubits, [0, 4, 7, 10, 14]); grp("qubit_band").to_csv(OUT / "exact_vs_sampled_by_qubit_band.csv")
d["ref_entropy_band"] = pd.cut(d.ref_entropy_bits, [-0.01, 0.5, 2, 5, 20]); grp("ref_entropy_band").to_csv(OUT / "exact_vs_sampled_by_ref_entropy.csv")
# abs error vs reference support / entropy (finite-shot bias grows with support)
R["spearman_absdiff_vs_ref_entropy"] = spearmanr(d.abs_diff, d.ref_entropy_bits, nan_policy="omit")[0]
R["spearman_absdiff_vs_ref_support"] = spearmanr(d.abs_diff, d.ref_support)[0]
# meas-marginal sensitivity
R["meas_flag_rate"] = float((d.B_ideal_meas < TAU).mean()); R["joint_meas_flag_disagree"] = int(((d.B_ideal_meas < TAU) != d.flag_ideal).sum())
json.dump(R, open(OUT / "exact_vs_sampled_summary.json", "w"), indent=2, default=lambda x: x if not hasattr(x, "item") else x.item())
print(json.dumps(R, indent=2, default=str)); print(tb); print(grp("operator").round(3))

"""
Step 03 (finite shots): observation process (ideal simulator, finite shots). No hardware noise is modelled.
For every P3 pair, the 36 unchanged OIS-scope rows and 86 reference self-comparisons, the stored 1024-shot OIS
process is re-created by multinomial sampling from the EXACT joint distributions:
   B_sampled(N) = 1 - JSD(p_hat_ref,N , p_hat_mut,N),  N in {1024, 8192},  R = 400 replicates per pair,
   reference and mutant samples drawn independently (the original run cached one reference sample per
   circuit x operator and reused it across severities; that correlation is not reproduced, stated as a limitation).
rng = numpy default_rng(20261001). Rows whose mutant joint distribution was pooled (bv_n14 pair, OTHER key) are
simulated only when the pooled mass is 0 (otherwise the pooled key would merge distinct sampled outcomes).
Outputs: per-pair simulation summary, stored-value calibration (percentile of the stored OIS within its simulated
distribution), flag-instability vs distance to the 0.95 boundary, self-comparison null.
"""
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str([_p for _p in _pl.Path(__file__).resolve().parents if (_p / 'repo_paths.py').exists()][0]))
from repo_paths import REPO, ANALYSIS, DATA, ORIG, SRC_ORIG, EXTERNAL  # repository-relative locations
import gzip, json
from pathlib import Path
import numpy as np, pandas as pd

PKG = Path(str(ANALYSIS)); OUT = PKG / "03_exact_behavior" / "finite_shots"; OUT.mkdir(exist_ok=True)
R = 400; NS = (1024, 8192); TAU = 0.95
rng = np.random.default_rng(20261001)
pairs = pd.read_csv(PKG / "03_exact_behavior/exact_vs_sampled/exact_vs_sampled_pairs_with_derived.csv")

def jsd_rows(P, Q):
    M = 0.5 * (P + Q)
    with np.errstate(divide="ignore", invalid="ignore"):
        a = np.where(P > 0, P * np.log2(P / M), 0.0).sum(1); b = np.where(Q > 0, Q * np.log2(Q / M), 0.0).sum(1)
    return np.sqrt(np.clip(0.5 * a + 0.5 * b, 0, None))

def simulate(pr, pm, N):
    keys = sorted(set(pr) | set(pm)); a = np.array([pr.get(k, 0.0) for k in keys]); b = np.array([pm.get(k, 0.0) for k in keys])
    a /= a.sum(); b /= b.sum()
    cr = rng.multinomial(N, a, size=R) / N; cm = rng.multinomial(N, b, size=R) / N
    return 1 - jsd_rows(cr, cm)

rows, selfrows = [], []
for ref, g in pairs.groupby("reference_id"):
    D = json.load(gzip.open(PKG / "03_exact_behavior/exact_distributions/dists" / f"{ref[:-5]}.json.gz", "rt"))
    pr = D["reference"]
    for N in NS:
        s = simulate(pr, pr, N)
        selfrows.append({"reference_id": ref, "N": N, "mean_B": s.mean(), "p_flag": float((s < TAU).mean()), "q05": np.quantile(s, 0.05),
                         "ref_support": len(pr)})
    for r in g.itertuples():
        pm = D[r.mutant_id]
        if "__OTHER__" in pm and pm["__OTHER__"] > 0:
            rows.append({"mutant_id": r.mutant_id, "simulated": False}); continue
        out = {"mutant_id": r.mutant_id, "simulated": True}
        for N in NS:
            s = simulate(pr, pm, N)
            out[f"mean_B_{N}"] = s.mean(); out[f"sd_B_{N}"] = s.std(); out[f"p_flag_{N}"] = float((s < TAU).mean())
            if N == 1024:
                out["stored_percentile"] = float((s < r.B_sampled).mean() + 0.5 * (s == r.B_sampled).mean())
                out["stored_in_central95"] = bool(np.quantile(s, 0.025) <= r.B_sampled <= np.quantile(s, 0.975))
        rows.append(out)
sim = pairs.merge(pd.DataFrame(rows), on="mutant_id", how="left")
sim.to_csv(OUT / "finite_shots_simulation_per_pair.csv", index=False)
selfdf = pd.DataFrame(selfrows); selfdf.to_csv(OUT / "finite_shots_self_comparison_null.csv", index=False)

S = {}
p3 = sim[sim.in_P3 & sim.simulated.fillna(False)]; un = sim[~sim.in_P3 & sim.simulated.fillna(False)]
S["P3_simulated"] = len(p3); S["P3_not_simulated_pooled_mass"] = int((~sim.simulated.fillna(False) & sim.in_P3).sum())
S["stored_in_central95_rate"] = float(p3.stored_in_central95.mean())
S["stored_percentile_quartiles"] = p3.stored_percentile.quantile([.25, .5, .75]).round(3).to_dict()
for N in NS:
    S[f"bias_mean_B{N}_minus_B_ideal"] = float((p3[f"mean_B_{N}"] - p3.B_ideal).mean())
    S[f"mean_sd_B{N}"] = float(p3[f"sd_B_{N}"].mean())
    # classification instability: expected disagreement with the ideal decision
    ideal_flag = p3.B_ideal < TAU
    S[f"expected_flag_disagreement_rate_{N}"] = float(np.where(ideal_flag, 1 - p3[f"p_flag_{N}"], p3[f"p_flag_{N}"]).mean())
    S[f"pairs_unstable_{N}"] = int(((p3[f"p_flag_{N}"] > 0.05) & (p3[f"p_flag_{N}"] < 0.95)).sum())
    S[f"ideal_identical_expected_flag_rate_{N}"] = float(p3[p3.ideal_identical][f"p_flag_{N}"].mean())
    S[f"self_null_mean_p_flag_{N}"] = float(selfdf[selfdf.N == N].p_flag.mean())
    S[f"self_null_refs_p_flag_gt_0.5_{N}"] = int((selfdf[selfdf.N == N].p_flag > 0.5).sum())
S["unchanged_rows_expected_flag_1024"] = float(un.p_flag_1024.mean()) if len(un) else None
S["unchanged_rows_stored_flag"] = int((un.B_sampled < TAU).sum()); S["unchanged_rows_n"] = len(un)
# instability vs distance to the boundary
p3 = p3.assign(dist=pd.cut(p3.B_ideal - TAU, [-1, -0.2, -0.1, -0.05, 0, 0.02, 0.05, 1.01]))
tab = p3.groupby("dist", observed=True).apply(lambda g: pd.Series({
    "n": len(g), "exp_disagree_1024": float(np.where(g.B_ideal < TAU, 1 - g.p_flag_1024, g.p_flag_1024).mean()),
    "exp_disagree_8192": float(np.where(g.B_ideal < TAU, 1 - g.p_flag_8192, g.p_flag_8192).mean()),
    "mean_bias_1024": float((g.mean_B_1024 - g.B_ideal).mean())}))
tab.to_csv(OUT / "finite_shots_instability_by_distance.csv")
for col in ["operator", "size_category"]:
    p3.groupby(col).apply(lambda g: pd.Series({"n": len(g), "exp_disagree_1024": float(np.where(g.B_ideal < TAU, 1 - g.p_flag_1024, g.p_flag_1024).mean()),
                                               "exp_disagree_8192": float(np.where(g.B_ideal < TAU, 1 - g.p_flag_8192, g.p_flag_8192).mean()),
                                               "mean_bias_1024": float((g.mean_B_1024 - g.B_ideal).mean())})).to_csv(OUT / f"finite_shots_by_{col}.csv")
selfdf.pivot(index="reference_id", columns="N", values="p_flag").join(
    pairs.drop_duplicates("reference_id").set_index("reference_id")[["ref_support", "ref_entropy_bits"]]).sort_values(1024, ascending=False).to_csv(
    OUT / "finite_shots_self_null_by_reference.csv")
# existing near-threshold shot-noise study vs exact
sn = pd.read_csv(str(ORIG / "shot_noise_robustness.csv")).rename(
    columns={"name": "reference_id", "anomaly": "operator"})
snm = sn.merge(pairs[["reference_id", "operator", "severity", "B_ideal", "in_P3", "ideal_identical"]], on=["reference_id", "operator", "severity"], how="left")
snm.to_csv(OUT / "finite_shots_existing_shot_noise_vs_exact.csv", index=False)
S["existing_shot_noise_rows"] = len(snm)
S["existing_8192_decision_matches_ideal"] = float(((snm.high_shot_OIS < TAU) == (snm.B_ideal < TAU)).mean())
S["existing_1024_base_decision_matches_ideal"] = float(((snm.base_OIS < TAU) == (snm.B_ideal < TAU)).mean())
S["existing_rows_ideal_identical"] = int(snm.ideal_identical.sum())
json.dump(S, open(OUT / "finite_shots_summary.json", "w"), indent=2, default=str)
print(json.dumps(S, indent=2, default=str)); print(tab.round(3)); print(selfdf.groupby("N").p_flag.describe())

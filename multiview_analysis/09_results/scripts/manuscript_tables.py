"""
Manuscript tables (CSV + LaTeX fragments) computed ONLY from the frozen analysis datasets.
Every number that appears in the revised manuscript comes from a file written here or from results_ledger.tsv.
Output: 09_results/manuscript/{tables/*.csv, tables/*.tex, numbers.json}
"""
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str([_p for _p in _pl.Path(__file__).resolve().parents if (_p / 'repo_paths.py').exists()][0]))
from repo_paths import REPO, ANALYSIS, DATA, ORIG, SRC_ORIG, EXTERNAL  # repository-relative locations
import json
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score

PKG = Path(str(ANALYSIS)); OUT = PKG / "09_results/manuscript"; (OUT / "tables").mkdir(parents=True, exist_ok=True)
TAU = 0.95
N = {}
x = pd.read_csv(PKG / "04_cross_view/cross_view_P3.csv")
P1 = pd.read_csv(PKG / "02_populations/population_generated.tsv", sep="\t")
P4 = pd.read_csv(PKG / "02_populations/population_semantics_controls.tsv", sep="\t")
gp = PKG / "07_robustness_and_baselines/ged_P3_recomputed.csv"; gc = PKG / "07_robustness_and_baselines/ged_controls_raw_aligned.csv"
if gp.exists():
    x = x.merge(pd.read_csv(gp)[["mutant_id", "GED_recomputed"]], on="mutant_id", how="left")
    x["GED"] = x.GED_recomputed
else:
    x["GED"] = x.GED_baseline
if gc.exists():
    P4 = P4.merge(pd.read_csv(gc), on="control_id", how="left")
x["folder"] = x.merge(P1[["mutant_id", "reference_path"]], on="mutant_id").reference_path.str.split("/").str[0].values
OPS = ["gate_deletion_1q", "gate_deletion_2q", "gate_insertion", "gate_reorder", "gate_substitution", "qubit_swap", "trojan_H", "trojan_NOT"]
OPN = {"gate_deletion_1q": "Single-qubit deletion", "gate_deletion_2q": "Two-qubit deletion", "gate_insertion": "Gate insertion",
       "gate_reorder": "Gate reordering", "gate_substitution": "Gate substitution", "qubit_swap": "Qubit swap",
       "trojan_H": "Trojan-H", "trojan_NOT": "Trojan-NOT"}
pct = lambda a, b: 100 * a / b if b else float("nan")

# Table: corpus
P1["folder"] = P1.reference_path.str.split("/").str[0]
rows = []
for f in ["small", "medium", "large"]:
    g = P1[P1.folder == f]
    rows.append({"Category": f.capitalize(), "refs": g.reference_id.nunique(), "generated": len(g),
                 "effective": int((g.mutation_status == "EFFECTIVE").sum()),
                 "ois_refs": g[g.ois_compatible].reference_id.nunique(),
                 "ois_effective": int((g.ois_compatible & (g.mutation_status == "EFFECTIVE")).sum())})
T = pd.DataFrame(rows); T.loc[len(T)] = ["Total"] + T.iloc[:, 1:].sum().tolist(); T.to_csv(OUT / "tables/corpus.csv", index=False)
N["corpus"] = T.to_dict("records")

# Table: RQ1 medians on P3
med = []
for op in OPS:
    g = x[x.operator == op]; r = {"Operator": OPN[op], "n": len(g)}
    for m, c in (("SIS", "SIS"), ("CISS", "IGS_main"), ("OIS", "B_ideal")):
        for s in (0.1, 0.3, 0.6):
            r[f"{m}_{s}"] = g[g.severity == s][c].median()
    med.append(r)
M = pd.DataFrame(med); M.to_csv(OUT / "tables/rq1_medians.csv", index=False)

# Table: blind spots on P3 (exact behaviour primary, sampled alongside)
def blind(g):
    b = g[g.SIS >= TAU]
    return {"blind": len(b), "ciss_rec": pct((b.IGS_main < TAU).sum(), len(b)), "ois_rec": pct((b.B_ideal < TAU).sum(), len(b)),
            "ois_s_rec": pct((b.B_sampled < TAU).sum(), len(b)), "both_missed": int(((b.IGS_main >= TAU) & (b.B_ideal < TAU)).sum())}
BS = [{"Group": f"Severity {s}", **blind(x[x.severity == s])} for s in (0.1, 0.3, 0.6)] + [{"Group": "All severities", **blind(x)}] + \
     [{"Group": OPN[op], **blind(x[x.operator == op])} for op in OPS]
BS = pd.DataFrame(BS); BS.to_csv(OUT / "tables/blind_spots.csv", index=False)
N["blind_all"] = BS[BS.Group == "All severities"].iloc[0].to_dict()
N["both_missed_subst_share"] = [int(((x.SIS >= TAU) & (x.IGS_main >= TAU) & (x.B_ideal < TAU) & (x.operator == "gate_substitution")).sum()),
                                int(((x.SIS >= TAU) & (x.IGS_main >= TAU) & (x.B_ideal < TAU)).sum())]
for s in (0.1, 0.6):
    b = BS[BS.Group == f"Severity {s}"].iloc[0]; N[f"both_missed_share_sev{s}"] = pct(b.both_missed, b.blind)

# Table: metric comparison (the multi-metric comparison)
MET = [("SIS", "SIS", "raw_SIS"), ("CISS", "IGS_main", "raw_IGS_main"), ("CISS equal weights", "IGS_equal_weights", "raw_IGS_equal_weights"),
       ("CISS without unitary", "IGS_no_unitary", "raw_IGS_no_unitary"), ("CISS without usage", "IGS_no_usage", "raw_IGS_no_usage"),
       ("CISS edge only", "IGS_topology_only", "raw_IGS_topology_only"), ("GSS", "GSD_baseline", "raw_GSD"), ("EJS", "EJS_baseline", "raw_EJS"),
       ("GES", "GES_baseline", "raw_GES"), ("GED", "GED", "raw_GED")]
pos = x[x.B_ideal < TAU]; nat = x[x.ideal_identical]
def thr(s, a):
    s = np.sort(s); return s[int(np.floor(a * len(s)))]
rng = np.random.default_rng(20261002)
cmp = []
for name, mc, cc in MET:
    r = {"Metric": name}
    r["hidden"] = pct((pos[mc] >= TAU).sum(), len(pos))
    have = cc in P4 and P4[cc].notna().all()
    r["ctl_flag"] = pct((P4[cc] < TAU).sum(), len(P4)) if have else np.nan
    r["nat_flag"] = pct((nat[mc] < TAU).sum(), len(nat))
    if have:
        y = np.r_[np.ones(len(pos)), np.zeros(len(P4))]; sc = -np.r_[pos[mc].values, P4[cc].values]
        r["auc"] = roc_auc_score(y, sc)
        for a in (0.05, 0.10):
            t = thr(P4[cc].values, a); r[f"sens{int(a*100)}"] = pct((pos[mc] < t).sum(), len(pos))
    per = []
    for ref, g in x.groupby("reference_id"):
        if len(g) >= 6 and g[mc].nunique() > 1 and g.B_ideal.nunique() > 1:
            per.append(spearmanr(g[mc], g.B_ideal)[0])
    per = np.array([p for p in per if not np.isnan(p)]); r["rho_within"] = per.mean()
    bs = [per[rng.integers(0, len(per), len(per))].mean() for _ in range(2000)]; r["rho_lo"], r["rho_hi"] = np.quantile(bs, [0.025, 0.975])
    cmp.append(r)
C = pd.DataFrame(cmp); C.to_csv(OUT / "tables/metric_comparison.csv", index=False)

# controls by type
ct = P4.groupby("control_type").agg(n=("control_id", "size"), SIS_core=("orig_SIS_core", lambda s: pct((s < TAU).sum(), len(s))),
                                     CISS_core=("orig_CISS_core", lambda s: pct((s < TAU).sum(), len(s))),
                                     SIS_raw=("raw_SIS", lambda s: pct((s < TAU).sum(), len(s))),
                                     CISS_raw=("raw_IGS_main", lambda s: pct((s < TAU).sum(), len(s))))
ct.to_csv(OUT / "tables/controls_by_type.csv")
N["controls_meanSIS_core"] = P4.orig_SIS_core.mean(); N["controls_meanCISS_core"] = P4.orig_CISS_core.mean()
N["controls_maxTVD_raw"] = P4.raw_TVD_joint.max()
N["natural_n"] = len(nat); N["natural_by_op"] = nat.operator.value_counts().to_dict()

# threshold sensitivity (0.90/0.95/0.99) on P3, exact behaviour
th = []
for t in (0.90, 0.95, 0.99):
    b = x[x.SIS >= t]
    th.append({"tau": t, "blind": len(b), "ciss_rec": pct((b.IGS_main < t).sum(), len(b)), "ois_rec": pct((b.B_ideal < t).sum(), len(b)),
               "ctl_SIS": pct((P4.raw_SIS < t).sum(), len(P4)), "ctl_CISS": pct((P4.raw_IGS_main < t).sum(), len(P4))})
pd.DataFrame(th).to_csv(OUT / "tables/threshold_sensitivity.csv", index=False)

# staged screening on P3
s1 = x.SIS < TAU; s2 = ~s1 & (x.IGS_main < TAU); s3 = ~s1 & ~s2
N["staged"] = {"n": len(x), "sis_flag": int(s1.sum()), "ciss_add": int(s2.sum()), "remaining": int(s3.sum()),
               "beh_in_sis": pct((s1 & (x.B_ideal < TAU)).sum(), s1.sum()), "beh_in_ciss": pct((s2 & (x.B_ideal < TAU)).sum(), s2.sum()),
               "beh_in_remaining": pct((s3 & (x.B_ideal < TAU)).sum(), s3.sum()), "beh_remaining_n": int((s3 & (x.B_ideal < TAU)).sum())}

# continuous association, global
N["assoc"] = {m: {"rho": spearmanr(x[c], x.B_ideal)[0], "r": np.corrcoef(x[c], x.B_ideal)[0, 1]} for m, c in
              (("SIS", "SIS"), ("CISS", "IGS_main"), ("GES", "GES_baseline"), ("GED", "GED"), ("GSS", "GSD_baseline"), ("EJS", "EJS_baseline"))}
N["assoc_SIS_CISS"] = {"rho": spearmanr(x.SIS, x.IGS_main)[0], "r": np.corrcoef(x.SIS, x.IGS_main)[0, 1]}
json.dump(N, open(OUT / "numbers.json", "w"), indent=2, default=float)
pd.set_option("display.width", 250)
print(T); print(M.round(3)); print(BS.round(2)); print(C.round(3)); print(ct.round(2)); print(pd.DataFrame(th).round(2)); print(json.dumps(N["staged"], indent=1, default=float)); print(json.dumps(N["assoc"], default=float))

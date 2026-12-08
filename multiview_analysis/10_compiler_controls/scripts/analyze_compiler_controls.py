#!/usr/bin/env python3
"""Analysis of compiler-derived controls and compiled mutants (descriptive; no metric is re-weighted or re-tuned).

Decisions fixed before the full run (protocol/protocol.json):
  * Deviation = 1 - score for every measure (large = flagged).
  * Behaviour-changing test = B_ideal < 0.95 (study's construct); sensitivity also reported for any exact
    difference (TV > 1e-8).
  * Original operating point: score < 0.95 for every measure (study's nominal threshold).
  * Calibrated operating point: the protocol's rule (analyze_pilot.calibrated_operating_point): 500 random
    splits of algorithm_id groups into halves (seed 42); cutoff = upper (1 - alpha) quantile ('higher') of the
    training controls' deviations; flag if deviation > cutoff; report the held-out control flag rate actually
    achieved and the held-out sensitivity. alpha = 0.05 and 0.10.
  * Cross-stage and stage-aligned analyses are separate. Stage-aligned benign controls whose two compiled
    circuits are identical carry no information about false alarms; they are counted and reported but the
    stage-aligned calibration uses only controls whose representation differs (if none: NOT_EVALUATED).
  * Uncertainty: resampling of algorithm_id groups (2,000 bootstrap draws, seed 20261009) for AUC and for
    rates at the original operating point.
"""
import argparse, json
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import rankdata

METRICS = ["SIS", "CISS", "GSS", "EJS", "GES", "GED"]
BENIGN = {"cross_stage": "compiler_benign_cross_stage", "stage_aligned": "compiler_benign_stage_aligned"}
MUTANT = {"cross_stage": "compiled_mutant_cross_stage", "stage_aligned": "compiled_mutant_stage_aligned"}


def auc(neg, pos):
    neg, pos = np.asarray(neg, float), np.asarray(pos, float)
    if len(neg) == 0 or len(pos) == 0:
        return np.nan
    r = rankdata(np.concatenate([neg, pos]))
    return float((r[len(neg):].sum() - len(pos) * (len(pos) + 1) / 2) / (len(neg) * len(pos)))


def boot_groups(df, fn, n=2000, seed=20261009):
    g = df.algorithm_id.unique(); idx = {a: df.index[df.algorithm_id == a] for a in g}
    rng = np.random.default_rng(seed); out = []
    for _ in range(n):
        s = rng.choice(g, len(g), replace=True)
        v = fn(df.loc[np.concatenate([idx[a] for a in s])])
        if v is not None and np.isfinite(v):
            out.append(v)
    return (float(np.quantile(out, .025)), float(np.quantile(out, .975))) if len(out) > 50 else (np.nan, np.nan)


def calibrated(ctrl, pos, alpha, n_splits=500, seed=42, by_operator=False):
    groups = sorted(set(ctrl.algorithm_id) | set(pos.algorithm_id))
    if len(groups) < 6:
        return {"status": "INSUFFICIENT_ALGORITHM_GROUPS", "n_groups": len(groups)}
    rng = np.random.default_rng(seed); res = {m: [] for m in METRICS}; opr = {m: {} for m in METRICS}
    for _ in range(n_splits):
        perm = rng.permutation(groups); tr = set(perm[:len(groups) // 2]); te = set(perm[len(groups) // 2:])
        ctr, cte, pte = ctrl[ctrl.algorithm_id.isin(tr)], ctrl[ctrl.algorithm_id.isin(te)], pos[pos.algorithm_id.isin(te)]
        if min(len(ctr), len(cte), len(pte)) == 0:
            continue
        for m in METRICS:
            cut = float(np.quantile(1 - ctr[f"score_{m}"], 1 - alpha, method="higher"))
            fl = (1 - pte[f"score_{m}"]) > cut
            res[m].append((float(((1 - cte[f"score_{m}"]) > cut).mean()), float(fl.mean()), cut))
            if by_operator:
                for op, v in fl.groupby(pte.mutation_operator):
                    opr[m].setdefault(op, []).append(float(v.mean()))
    out = {}
    for m in METRICS:
        a = np.array(res[m])
        if len(a) < 30:
            out[m] = {"status": "INSUFFICIENT_VALID_SPLITS", "n_splits": len(a)}; continue
        out[m] = {"n_splits": len(a), "achieved_control_flag_rate": float(a[:, 0].mean()),
                  "achieved_control_flag_rate_q025": float(np.quantile(a[:, 0], .025)),
                  "achieved_control_flag_rate_q975": float(np.quantile(a[:, 0], .975)),
                  "sensitivity": float(a[:, 1].mean()), "sensitivity_q025": float(np.quantile(a[:, 1], .025)),
                  "sensitivity_q975": float(np.quantile(a[:, 1], .975)), "median_cutoff_deviation": float(np.median(a[:, 2])),
                  "achieved_control_flag_rate_median": float(np.median(a[:, 0])), "sensitivity_median": float(np.median(a[:, 1]))}
        if by_operator:
            out[m]["sensitivity_by_operator"] = {op: float(np.mean(v)) for op, v in sorted(opr[m].items())}
    # share of splits in which one measure detects more than another (paired: same split, same cutoff rule)
    ok = [m for m in METRICS if len(res[m]) >= 30 and len(res[m]) == len(res[METRICS[0]])]
    out["_paired_share_of_splits"] = {f"{x}>{y}": float(np.mean(np.array(res[x])[:, 1] > np.array(res[y])[:, 1]))
                                      for x in ok for y in ok if x != y}
    return out


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--input", required=True, type=Path); ap.add_argument("--output", required=True, type=Path)
    a = ap.parse_args(); a.output.mkdir(parents=True, exist_ok=True)
    d = pd.read_csv(a.input / "cases.csv", low_memory=False)
    errs = json.load(open(a.input / "errors.json"))
    d = d[d.metric_status == "COMPLETED"].copy()
    for c in ["representation_changed", "observationally_equivalent_1e_8", "behavior_change_0_95"]:
        d[c] = d[c].astype(str) == "True"
    rep = {"n_cases": int(len(d)), "n_errors_or_exclusions": len(errs),
           "exclusions_by_stage": pd.Series([e["stage"] for e in errs]).value_counts().to_dict() if errs else {},
           "n_references": int(d.circuit_id.nunique()), "n_algorithms": int(d.algorithm_id.nunique())}
    # composition
    comp = d.groupby(["case_type", "transform"]).agg(
        n=("circuit_id", "size"), references=("circuit_id", "nunique"), algorithms=("algorithm_id", "nunique"),
        representation_changed=("representation_changed", "sum"), equivalent_exact=("observationally_equivalent_1e_8", "sum"),
        behavior_change_0_95=("behavior_change_0_95", "sum")).reset_index()
    comp.to_csv(a.output / "composition.csv", index=False)
    # original operating point (score < 0.95)
    rows = []
    for cmp_, bt in BENIGN.items():
        dd = d[d.case_type.isin([bt, MUTANT[cmp_]])]
        allg = dd if cmp_ == "cross_stage" else dd[dd["transform"].isin(sorted(d[(d.case_type == bt) & d.representation_changed]["transform"].unique()))]
        for tf, g in list(dd.groupby("transform")) + [("ALL", allg)]:
            c = g[g.case_type == bt]; cinf = c[c.representation_changed]
            p = g[(g.case_type == MUTANT[cmp_]) & g.behavior_change_0_95]
            q = g[(g.case_type == MUTANT[cmp_]) & ~g.observationally_equivalent_1e_8]
            pres = g[(g.case_type == MUTANT[cmp_]) & g.observationally_equivalent_1e_8]
            for m in METRICS:
                rows.append({"comparison": cmp_, "transform": tf, "metric": m,
                             "n_controls": len(c), "n_controls_repr_changed": len(cinf),
                             "control_flag_rate_0_95": (c[f"score_{m}"] < .95).mean() if len(c) else np.nan,
                             "control_flag_rate_0_95_repr_changed": (cinf[f"score_{m}"] < .95).mean() if len(cinf) else np.nan,
                             "n_behavior_changing": len(p),
                             "sensitivity_0_95": (p[f"score_{m}"] < .95).mean() if len(p) else np.nan,
                             "sensitivity_0_95_any_exact_difference": (q[f"score_{m}"] < .95).mean() if len(q) else np.nan,
                             "n_behavior_preserving_mutants": len(pres),
                             "flag_rate_0_95_behavior_preserving_mutants": (pres[f"score_{m}"] < .95).mean() if len(pres) else np.nan,
                             "median_control_score": c[f"score_{m}"].median() if len(c) else np.nan})
    orig_op = pd.DataFrame(rows)
    # continuity: original (uncompiled) pairs of the same references, same rule
    o = d[d.case_type == "original_mutant"]; op_ = o[o.behavior_change_0_95]
    cont = pd.DataFrame([{"metric": m, "n_behavior_changing": len(op_), "sensitivity_0_95_uncompiled": (op_[f"score_{m}"] < .95).mean()} for m in METRICS])
    cont.to_csv(a.output / "continuity_uncompiled_pairs.csv", index=False)
    # AUC with algorithm-level bootstrap
    arows = []
    for cmp_, bt in BENIGN.items():
        sets = {"ALL": d}
        sets.update({tf: d[d["transform"] == tf] for tf in sorted(d["transform"].unique()) if tf != "none"})
        if cmp_ == "stage_aligned":   # pooled scope = transforms that produced informative (differing) seed-pair controls
            inf_tf = sorted(d[(d.case_type == bt) & d.representation_changed]["transform"].unique())
            sets["ALL"] = d[d["transform"].isin(inf_tf)]
        for tf, g in sets.items():
            c = g[g.case_type == bt]
            if cmp_ == "stage_aligned":
                c = c[c.representation_changed]
            p = g[(g.case_type == MUTANT[cmp_]) & g.behavior_change_0_95]
            if len(c) == 0 or len(p) == 0:
                for m in METRICS:
                    arows.append({"comparison": cmp_, "transform": tf, "metric": m, "n_controls": len(c), "n_positive": len(p), "auc": np.nan, "status": "NOT_EVALUATED"})
                continue
            both = pd.concat([c, p])
            for m in METRICS:
                f = lambda x, m=m: auc(1 - x[x.case_type == bt][f"score_{m}"], 1 - x[x.case_type == MUTANT[cmp_]][f"score_{m}"])
                lo, hi = boot_groups(both.reset_index(drop=True), f, n=1000)
                arows.append({"comparison": cmp_, "transform": tf, "metric": m, "n_controls": len(c), "n_positive": len(p),
                              "auc": f(both), "auc_ci_lo": lo, "auc_ci_hi": hi, "status": "EVALUATED"})
    pd.DataFrame(arows).to_csv(a.output / "auc.csv", index=False)
    # bootstrap CIs for the pooled original-operating-point rates
    ci = []
    for cmp_, bt in BENIGN.items():
        g = d[d.case_type.isin([bt, MUTANT[cmp_]])]
        if cmp_ == "stage_aligned":
            g = g[g["transform"].isin(sorted(d[(d.case_type == bt) & d.representation_changed]["transform"].unique())) & ((g.case_type != bt) | g.representation_changed)]
        g = g.reset_index(drop=True)
        for m in METRICS:
            fc = lambda x, m=m: (x[x.case_type == bt][f"score_{m}"] < .95).mean() if (x.case_type == bt).any() else None
            fp = lambda x, m=m: (x[(x.case_type == MUTANT[cmp_]) & x.behavior_change_0_95][f"score_{m}"] < .95).mean() if ((x.case_type == MUTANT[cmp_]) & x.behavior_change_0_95).any() else None
            l1, h1 = boot_groups(g, fc, n=1000); l2, h2 = boot_groups(g, fp, n=1000)
            ci.append({"comparison": cmp_, "metric": m, "control_flag_rate_ci_lo": l1, "control_flag_rate_ci_hi": h1, "sensitivity_ci_lo": l2, "sensitivity_ci_hi": h2})
    orig_op = orig_op.merge(pd.DataFrame(ci).assign(transform="ALL"), on=["comparison", "metric", "transform"], how="left")
    orig_op.to_csv(a.output / "original_operating_point.csv", index=False)
    # calibrated operating points
    cal = {}
    for cmp_, bt in BENIGN.items():
        cal[cmp_] = {}
        scopes = {"ALL": d}
        scopes.update({tf: d[d["transform"] == tf] for tf in sorted(d["transform"].unique()) if tf != "none"})
        if cmp_ == "stage_aligned":
            inf_tf = sorted(d[(d.case_type == bt) & d.representation_changed]["transform"].unique())
            scopes["ALL"] = d[d["transform"].isin(inf_tf)]
        for tf, g in scopes.items():
            c = g[g.case_type == bt]
            n_ident = int((~c.representation_changed).sum())
            if cmp_ == "stage_aligned":
                c = c[c.representation_changed]
            p = g[(g.case_type == MUTANT[cmp_]) & g.behavior_change_0_95]
            entry = {"n_controls_used": len(c), "n_controls_identical_excluded": n_ident if cmp_ == "stage_aligned" else 0,
                     "n_control_algorithms": int(c.algorithm_id.nunique()), "n_positive": len(p), "n_positive_algorithms": int(p.algorithm_id.nunique())}
            if len(c) == 0 or c.algorithm_id.nunique() < 6:
                entry["status"] = "NOT_EVALUATED: fewer than 6 algorithm groups with informative controls"
            else:
                entry["status"] = "EVALUATED"
                for al in (0.05, 0.10):
                    entry[f"alpha_{al}"] = calibrated(c, p, al, by_operator=(tf == "ALL"))
            cal[cmp_][tf] = entry
    # reference: the study's cancelling-pair controls (complete-circuit aligned scores) with the SAME procedure and
    # the SAME positives (uncompiled behaviour-changing mutants of the same 76 references)
    A = Path(__file__).resolve().parents[2]
    P4 = pd.read_csv(A / "02_populations/population_semantics_controls.tsv", sep="\t")
    gc = pd.read_csv(A / "07_robustness_and_baselines/ged_controls_raw_aligned.csv")
    P4 = P4.merge(gc, on="control_id")
    cp = pd.DataFrame({"algorithm_id": P4.algorithm_id, "score_SIS": P4.raw_SIS, "score_CISS": P4.raw_IGS_main,
                       "score_GSS": P4.raw_GSD, "score_EJS": P4.raw_EJS, "score_GES": P4.raw_GES, "score_GED": P4.raw_GED})
    op_pos = d[(d.case_type == "original_mutant") & d.behavior_change_0_95]
    cal["reference_cancelling_pairs"] = {"ALL": {"n_controls_used": len(cp), "n_control_algorithms": int(cp.algorithm_id.nunique()),
        "n_positive": len(op_pos), "n_positive_algorithms": int(op_pos.algorithm_id.nunique()), "status": "EVALUATED",
        **{f"alpha_{al}": calibrated(cp, op_pos, al) for al in (0.05, 0.10)}}}
    cpa = pd.concat([cp.assign(case_type="cp"), op_pos.assign(case_type="pos")])
    for m in METRICS:
        f = lambda x, m=m: auc(1 - x[x.case_type == "cp"][f"score_{m}"], 1 - x[x.case_type == "pos"][f"score_{m}"])
        lo, hi = boot_groups(cpa.reset_index(drop=True), f, n=1000)
        arows.append({"comparison": "reference_cancelling_pairs", "transform": "none", "metric": m, "n_controls": len(cp),
                      "n_positive": len(op_pos), "auc": f(cpa), "auc_ci_lo": lo, "auc_ci_hi": hi, "status": "EVALUATED"})
    pd.DataFrame(arows).to_csv(a.output / "auc.csv", index=False)
    json.dump(cal, open(a.output / "calibrated_operating_points.json", "w"), indent=1)
    flat = []
    for cmp_, v in cal.items():
        for tf, e in v.items():
            for al in (0.05, 0.10):
                for m, r in e.get(f"alpha_{al}", {}).items():
                    if m.startswith("_"):
                        continue
                    flat.append({"comparison": cmp_, "transform": tf, "target_flag_rate": al, "metric": m,
                                 **{k: r.get(k) for k in ["achieved_control_flag_rate", "achieved_control_flag_rate_q025", "achieved_control_flag_rate_q975",
                                                          "sensitivity", "sensitivity_q025", "sensitivity_q975", "median_cutoff_deviation", "n_splits",
                                                          "achieved_control_flag_rate_median", "sensitivity_median"]}})
    pd.DataFrame(flat).to_csv(a.output / "calibrated_operating_points.csv", index=False)
    # costs
    cost = []
    for tf, g in d[d["transform"] != "none"].groupby("transform"):
        r = {"transform": tf, "median_compile_ms_reference": g[g.case_type == "compiler_benign_cross_stage"].compile_ms.median(),
             "median_compile_ms_mutant": g[g.case_type == "compiled_mutant_cross_stage"].compile_ms.median(),
             "median_ops_ratio_compiled_to_reference": (g[g.case_type == "compiler_benign_cross_stage"].right_n_ops / g[g.case_type == "compiler_benign_cross_stage"].left_n_ops).median(),
             "median_2q_ratio": (g[g.case_type == "compiler_benign_cross_stage"].right_n_2q / g[g.case_type == "compiler_benign_cross_stage"].left_n_2q.replace(0, np.nan)).median(),
             "median_depth_ratio": (g[g.case_type == "compiler_benign_cross_stage"].right_depth / g[g.case_type == "compiler_benign_cross_stage"].left_depth.replace(0, np.nan)).median(),
             "identity_return_rate": g[g.case_type == "compiler_benign_cross_stage"].identity_return.astype(str).eq("True").mean()}
        for m in METRICS:
            r[f"median_score_ms_{m}"] = 1000 * g[f"time_s_{m}"].median()
        cost.append(r)
    pd.DataFrame(cost).to_csv(a.output / "costs.csv", index=False)
    # per-operator at the original operating point (cross-stage)
    po = d[(d.case_type == "compiled_mutant_cross_stage") & d.behavior_change_0_95]
    po.groupby("mutation_operator")[[f"score_{m}" for m in METRICS]].apply(lambda x: (x < .95).mean()).assign(
        n=po.groupby("mutation_operator").size()).to_csv(a.output / "per_operator_sensitivity_0_95_cross_stage.csv")
    rep["composition"] = comp.to_dict(orient="records")
    json.dump(rep, open(a.output / "summary.json", "w"), indent=1, default=str)
    print(json.dumps({k: rep[k] for k in ["n_cases", "n_errors_or_exclusions", "n_references", "n_algorithms"]}, indent=1))


if __name__ == "__main__":
    main()

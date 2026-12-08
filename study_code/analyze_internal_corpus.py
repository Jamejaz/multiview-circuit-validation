#!/usr/bin/env python3
"""Analyze full_metric_corpus.csv for the internal empirical study.

Scopes are kept separate:
- Full corpus: all rows with SIS and CISS (legacy column IGS_main).
- OIS subset: rows with non-missing OIS.

Scores are similarities. A score < threshold is treated as a flag.
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


REQUIRED = [
    "name", "size_category", "qubits", "gates", "anomaly", "severity",
    "SIS", "OIS", "IGS_main", "IGS_equal_weights", "IGS_no_unitary",
    "IGS_no_usage", "IGS_topology_only", "GSD_baseline",
    "EJS_baseline", "GES_baseline",
]

NUMERIC = [
    "qubits", "gates", "severity", "SIS", "OIS", "IGS_main",
    "IGS_equal_weights", "IGS_no_unitary", "IGS_no_usage",
    "IGS_topology_only", "GSD_baseline", "EJS_baseline", "GES_baseline",
]

BASELINES = {
    "SIS": "SIS",
    "GSD_baseline": "Global structural similarity",
    "EJS_baseline": "Edge-Jaccard similarity",
    "GES_baseline": "Gate-sequence edit similarity",
    "IGS_main": "CISS (main)",
}

ABLATIONS = {
    "IGS_main": "CISS (main)",
    "IGS_equal_weights": "CISS (equal weights)",
    "IGS_no_unitary": "CISS (without unitary features)",
    "IGS_no_usage": "CISS (without qubit-usage component)",
    "IGS_topology_only": "CISS (topology only)",
}


def args() -> argparse.Namespace:
    p = argparse.ArgumentParser()
    p.add_argument("--input", required=True)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--threshold", type=float, default=0.95)
    p.add_argument("--bootstrap", type=int, default=2000)
    p.add_argument("--bootstrap-seed", type=int, default=2026)
    return p.parse_args()


def wilson(k: int, n: int) -> tuple[float, float]:
    if n == 0:
        return np.nan, np.nan
    z = 1.959963984540054
    phat = k / n
    den = 1 + z * z / n
    center = (phat + z * z / (2 * n)) / den
    margin = z * math.sqrt(phat * (1 - phat) / n + z * z / (4 * n * n)) / den
    return 100 * (center - margin), 100 * (center + margin)


def pairwise(x: pd.Series, y: pd.Series) -> pd.DataFrame:
    return pd.concat([x, y], axis=1).dropna()


def correlations(x: pd.Series, y: pd.Series) -> dict:
    d = pairwise(x, y)
    if len(d) < 3 or d.iloc[:, 0].nunique() < 2 or d.iloc[:, 1].nunique() < 2:
        return {"n": len(d), "pearson_r": np.nan, "pearson_p": np.nan,
                "R2": np.nan, "spearman_rho": np.nan, "spearman_p": np.nan}
    pr = stats.pearsonr(d.iloc[:, 0], d.iloc[:, 1])
    sr = stats.spearmanr(d.iloc[:, 0], d.iloc[:, 1])
    return {
        "n": len(d), "pearson_r": float(pr.statistic), "pearson_p": float(pr.pvalue),
        "R2": float(pr.statistic ** 2), "spearman_rho": float(sr.statistic),
        "spearman_p": float(sr.pvalue),
    }


def bootstrap_spearman(x: pd.Series, y: pd.Series, reps: int, seed: int) -> tuple[float, float]:
    d = pairwise(x, y).to_numpy(float)
    if reps <= 0 or len(d) < 3:
        return np.nan, np.nan
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(reps):
        s = d[rng.integers(0, len(d), len(d))]
        if np.unique(s[:, 0]).size < 2 or np.unique(s[:, 1]).size < 2:
            continue
        rho = stats.spearmanr(s[:, 0], s[:, 1]).statistic
        if np.isfinite(rho):
            vals.append(float(rho))
    if not vals:
        return np.nan, np.nan
    return tuple(np.percentile(vals, [2.5, 97.5]).tolist())


def cohen_d(a: pd.Series, b: pd.Series) -> float:
    a = pd.to_numeric(a, errors="coerce").dropna().to_numpy(float)
    b = pd.to_numeric(b, errors="coerce").dropna().to_numpy(float)
    if len(a) < 2 or len(b) < 2:
        return np.nan
    pooled = ((len(a) - 1) * np.var(a, ddof=1) + (len(b) - 1) * np.var(b, ddof=1)) / (len(a) + len(b) - 2)
    if pooled <= 0:
        return np.nan
    return float((np.mean(a) - np.mean(b)) / math.sqrt(pooled))


def auc_rank(y: pd.Series, score: pd.Series) -> float:
    d = pd.DataFrame({"y": y, "score": score}).dropna()
    d["y"] = d["y"].astype(int)
    n1 = int((d["y"] == 1).sum())
    n0 = int((d["y"] == 0).sum())
    if n1 == 0 or n0 == 0:
        return np.nan
    ranks = stats.rankdata(d["score"].to_numpy(float), method="average")
    rank_sum = ranks[d["y"].to_numpy() == 1].sum()
    return float((rank_sum - n1 * (n1 + 1) / 2) / (n1 * n0))


def descriptive(df: pd.DataFrame, groups: list[str], metrics: list[str]) -> pd.DataFrame:
    rows = []
    for keys, s in df.groupby(groups, observed=True, dropna=False):
        if not isinstance(keys, tuple):
            keys = (keys,)
        row = dict(zip(groups, keys))
        row.update(n=len(s), circuits=s["name"].nunique())
        for m in metrics:
            v = s[m].dropna()
            row.update({
                f"{m}_n": len(v), f"{m}_mean": v.mean(), f"{m}_std": v.std(),
                f"{m}_median": v.median(), f"{m}_q1": v.quantile(.25),
                f"{m}_q3": v.quantile(.75), f"{m}_min": v.min(), f"{m}_max": v.max(),
            })
        rows.append(row)
    return pd.DataFrame(rows)


def detection(df: pd.DataFrame, groups: list[str], metrics: list[str], threshold: float) -> pd.DataFrame:
    rows = []
    for keys, s in df.groupby(groups, observed=True, dropna=False):
        if not isinstance(keys, tuple):
            keys = (keys,)
        row = dict(zip(groups, keys))
        row.update(n=len(s), circuits=s["name"].nunique())
        for m in metrics:
            v = s[m].dropna()
            k = int((v < threshold).sum())
            lo, hi = wilson(k, len(v))
            row.update({
                f"{m}_available": len(v), f"{m}_flagged": k,
                f"{m}_flag_rate_pct": 100 * k / len(v) if len(v) else np.nan,
                f"{m}_ci95_low_pct": lo, f"{m}_ci95_high_pct": hi,
            })
        rows.append(row)
    return pd.DataFrame(rows)


def blindspot_tables(full: pd.DataFrame, ois: pd.DataFrame, t: float):
    rows = []
    for scope, d, has_ois in [
        ("Full corpus: SIS/CISS", full, False),
        ("OIS-compatible subset: SIS/CISS/OIS", ois, True),
    ]:
        blind = d["SIS"] >= t
        n_blind = int(blind.sum())
        ciss = int((blind & (d["IGS_main"] < t)).sum())
        ois_count = int((blind & (d["OIS"] < t)).sum()) if has_ois else np.nan
        hidden = int((blind & (d["IGS_main"] >= t) & (d["OIS"] < t)).sum()) if has_ois else np.nan
        rows.append({
            "scope": scope, "n": len(d), "circuits": d["name"].nunique(),
            "SIS_blindspots": n_blind, "SIS_blindspot_rate_pct": 100*n_blind/len(d),
            "CISS_detected": ciss, "CISS_recovery_pct": 100*ciss/n_blind if n_blind else np.nan,
            "OIS_detected": ois_count,
            "OIS_recovery_pct": 100*ois_count/n_blind if has_ois and n_blind else np.nan,
            "hidden_from_SIS_and_CISS_but_OIS_visible": hidden,
        })

    def stratify(col: str) -> pd.DataFrame:
        out = []
        for value, s in ois.groupby(col, observed=True):
            blind = s["SIS"] >= t
            n_blind = int(blind.sum())
            ciss = int((blind & (s["IGS_main"] < t)).sum())
            ois_d = int((blind & (s["OIS"] < t)).sum())
            hidden = int((blind & (s["IGS_main"] >= t) & (s["OIS"] < t)).sum())
            out.append({
                col: value, "n": len(s), "circuits": s["name"].nunique(),
                "SIS_blindspots": n_blind, "SIS_blindspot_rate_pct": 100*n_blind/len(s),
                "CISS_detected": ciss, "CISS_recovery_pct": 100*ciss/n_blind if n_blind else np.nan,
                "OIS_detected": ois_d, "OIS_recovery_pct": 100*ois_d/n_blind if n_blind else np.nan,
                "hidden_from_SIS_and_CISS_but_OIS_visible": hidden,
            })
        return pd.DataFrame(out)

    return pd.DataFrame(rows), stratify("severity"), stratify("anomaly")


def metric_validation_row(df: pd.DataFrame, col: str, label: str, t: float, reps: int, seed: int) -> dict:
    row = {"metric": label, "column": col}
    row.update(correlations(df[col], df["OIS"]))
    lo, hi = bootstrap_spearman(df[col], df["OIS"], reps, seed)
    row["spearman_ci95_low"] = lo
    row["spearman_ci95_high"] = hi
    visible = df["OIS"] < t
    deviation = 1 - df[col]
    flagged = df[col] < t
    row["cohen_d_deviation_visible_vs_not"] = cohen_d(deviation[visible], deviation[~visible])
    row["roc_auc_deviation_for_OIS_visible"] = auc_rank(visible.astype(int), deviation)
    row["flagged_count"] = int(flagged.sum())
    row["flag_rate_pct"] = 100 * flagged.mean()
    row["behaviorally_visible_count"] = int(visible.sum())
    row["coverage_of_behaviorally_visible_pct"] = 100 * int((flagged & visible).sum()) / int(visible.sum())
    low = int((~visible).sum())
    row["representation_only_rate_pct"] = 100 * int((flagged & ~visible).sum()) / low if low else np.nan
    row["unique_values"] = int(df[col].nunique())
    row["pct_equal_1"] = 100 * np.isclose(df[col], 1.0).mean()
    return row


def staged(df: pd.DataFrame, t: float, group: str | None = None) -> pd.DataFrame:
    grouped = [("All", df)] if group is None else df.groupby(group, observed=True)
    rows = []
    for value, s in grouped:
        visible = s["OIS"] < t
        total_visible = int(visible.sum())
        masks = {
            "Stage 1: SIS flag": s["SIS"] < t,
            "Stage 2: additional CISS flag": (s["SIS"] >= t) & (s["IGS_main"] < t),
            "Stage 3: routed to OIS": (s["SIS"] >= t) & (s["IGS_main"] >= t),
        }
        for name, mask in masks.items():
            n = int(mask.sum())
            vis = int((mask & visible).sum())
            rows.append({
                "group": value, "stage": name, "cases": n,
                "share_of_subset_pct": 100*n/len(s), "OIS_visible_cases": vis,
                "OIS_visible_rate_within_stage_pct": 100*vis/n if n else np.nan,
                "share_of_all_OIS_visible_cases_pct": 100*vis/total_visible if total_visible else np.nan,
            })
        early = masks["Stage 1: SIS flag"] | masks["Stage 2: additional CISS flag"]
        n = int(early.sum())
        vis = int((early & visible).sum())
        rows.append({
            "group": value, "stage": "Combined early representation-level flag",
            "cases": n, "share_of_subset_pct": 100*n/len(s), "OIS_visible_cases": vis,
            "OIS_visible_rate_within_stage_pct": 100*vis/n if n else np.nan,
            "share_of_all_OIS_visible_cases_pct": 100*vis/total_visible if total_visible else np.nan,
        })
    return pd.DataFrame(rows)


def main() -> None:
    a = args()
    inp = Path(a.input)
    out = Path(a.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(inp)
    missing = [c for c in REQUIRED if c not in df.columns]
    if missing:
        raise ValueError("Missing columns: " + ", ".join(missing))
    for c in NUMERIC:
        df[c] = pd.to_numeric(df[c], errors="coerce")

    if df[[c for c in REQUIRED if c != "OIS"]].isna().any().any():
        bad = df[[c for c in REQUIRED if c != "OIS"]].isna().sum()
        raise ValueError("Unexpected missing values:\n" + bad[bad > 0].to_string())

    full = df.dropna(subset=["SIS", "IGS_main"]).copy()
    ois = df.dropna(subset=["SIS", "IGS_main", "OIS"]).copy()

    audit = pd.DataFrame([
        ["Total rows", len(df)], ["Unique circuits", df["name"].nunique()],
        ["Mutation operators", df["anomaly"].nunique()], ["Severity levels", df["severity"].nunique()],
        ["SIS available", df["SIS"].notna().sum()], ["CISS available", df["IGS_main"].notna().sum()],
        ["OIS available", df["OIS"].notna().sum()], ["OIS-compatible circuits", ois["name"].nunique()],
        ["OIS minimum qubits", ois["qubits"].min()], ["OIS maximum qubits", ois["qubits"].max()],
        ["Threshold", a.threshold],
    ], columns=["item", "value"])
    audit.to_csv(out / "table_00_dataset_audit.csv", index=False)

    descriptive(full, ["anomaly", "severity"], ["SIS", "IGS_main"]).to_csv(
        out / "table_01_full_metric_summary_by_operator_severity.csv", index=False)
    detection(full, ["anomaly", "severity"], ["SIS", "IGS_main"], a.threshold).to_csv(
        out / "table_02_full_detection_by_operator_severity.csv", index=False)
    descriptive(ois, ["anomaly", "severity"], ["SIS", "IGS_main", "OIS"]).to_csv(
        out / "table_03_ois_subset_metric_summary_by_operator_severity.csv", index=False)
    detection(ois, ["anomaly", "severity"], ["SIS", "IGS_main", "OIS"], a.threshold).to_csv(
        out / "table_04_ois_subset_detection_by_operator_severity.csv", index=False)

    b0, bs, bo = blindspot_tables(full, ois, a.threshold)
    b0.to_csv(out / "table_05_blindspot_overall.csv", index=False)
    bs.to_csv(out / "table_06_blindspot_by_severity.csv", index=False)
    bo.to_csv(out / "table_07_blindspot_by_operator.csv", index=False)

    corr_rows = []
    for i, (x, y, label) in enumerate([
        ("SIS", "OIS", "SIS vs OIS"), ("IGS_main", "OIS", "CISS vs OIS"),
        ("SIS", "IGS_main", "SIS vs CISS"),
    ]):
        row = {"comparison": label, "x": x, "y": y}
        row.update(correlations(ois[x], ois[y]))
        lo, hi = bootstrap_spearman(ois[x], ois[y], a.bootstrap, a.bootstrap_seed + i)
        row["spearman_ci95_low"] = lo
        row["spearman_ci95_high"] = hi
        corr_rows.append(row)
    pd.DataFrame(corr_rows).to_csv(out / "table_08_correlations_pooled.csv", index=False)

    rows = []
    for severity, s in ois.groupby("severity", observed=True):
        for x, y, label in [("SIS", "OIS", "SIS vs OIS"), ("IGS_main", "OIS", "CISS vs OIS")]:
            r = {"severity": severity, "comparison": label, "x": x, "y": y}
            r.update(correlations(s[x], s[y]))
            rows.append(r)
    pd.DataFrame(rows).to_csv(out / "table_09_correlations_by_severity.csv", index=False)

    rows = []
    for anomaly, s in ois.groupby("anomaly", observed=True):
        for x, y, label in [("SIS", "OIS", "SIS vs OIS"), ("IGS_main", "OIS", "CISS vs OIS")]:
            r = {"anomaly": anomaly, "comparison": label, "x": x, "y": y}
            r.update(correlations(s[x], s[y]))
            rows.append(r)
    pd.DataFrame(rows).to_csv(out / "table_10_correlations_by_operator.csv", index=False)

    baseline = pd.DataFrame([
        metric_validation_row(ois, col, label, a.threshold, a.bootstrap, a.bootstrap_seed + 10 + i)
        for i, (col, label) in enumerate(BASELINES.items())
    ])
    baseline.to_csv(out / "table_baseline_pooled.csv", index=False)

    rows = []
    for anomaly, s in ois.groupby("anomaly", observed=True):
        for col, label in BASELINES.items():
            r = metric_validation_row(s, col, label, a.threshold, 0, a.bootstrap_seed)
            r["anomaly"] = anomaly
            rows.append(r)
    pd.DataFrame(rows).to_csv(out / "table_baseline_by_operator.csv", index=False)

    ablation = pd.DataFrame([
        metric_validation_row(ois, col, label, a.threshold, a.bootstrap, a.bootstrap_seed + 30 + i)
        for i, (col, label) in enumerate(ABLATIONS.items())
    ])
    ablation.to_csv(out / "table_ablation_pooled.csv", index=False)

    rows = []
    for anomaly, s in ois.groupby("anomaly", observed=True):
        for col, label in ABLATIONS.items():
            r = metric_validation_row(s, col, label, a.threshold, 0, a.bootstrap_seed)
            r["anomaly"] = anomaly
            rows.append(r)
    pd.DataFrame(rows).to_csv(out / "table_ablation_by_operator.csv", index=False)

    staged(ois, a.threshold).to_csv(out / "table_staged_pipeline_summary.csv", index=False)
    staged(ois, a.threshold, "severity").to_csv(out / "table_staged_pipeline_by_severity.csv", index=False)

    sis_flag = ois["SIS"] < a.threshold
    ciss_flag = ois["IGS_main"] < a.threshold
    vis = ois["OIS"] < a.threshold
    classes = np.select(
        [sis_flag & ciss_flag, sis_flag & ~ciss_flag, ~sis_flag & ciss_flag, ~sis_flag & ~ciss_flag],
        ["SIS and CISS flag", "SIS only", "CISS only", "Neither SIS nor CISS"],
    )
    v = pd.DataFrame({
        "preexecution_class": classes,
        "behavioral_class": np.where(vis, "OIS visible", "OIS low deviation"),
    })
    v = v.groupby(["preexecution_class", "behavioral_class"], observed=True).size().reset_index(name="count")
    v["pct_of_ois_subset"] = 100 * v["count"] / len(ois)
    v.to_csv(out / "table_visibility_classes.csv", index=False)

    size = df.groupby("size_category", observed=True).agg(
        rows=("name", "size"), circuits=("name", "nunique"),
        SIS_available=("SIS", "count"), CISS_available=("IGS_main", "count"), OIS_available=("OIS", "count"),
    ).reset_index()
    size.to_csv(out / "table_size_category_availability.csv", index=False)

    report = [
        "# Internal full-metric corpus analysis", "",
        f"- Total rows: **{len(df):,}**", f"- Full SIS/CISS rows: **{len(full):,}**",
        f"- OIS-compatible rows: **{len(ois):,}**", f"- Threshold: **{a.threshold:.2f}**", "",
        "## Blind-spot headline", "", b0.to_markdown(index=False, floatfmt=".4f"), "",
        "## Baseline comparison", "",
        baseline[["metric", "n", "pearson_r", "R2", "spearman_rho", "cohen_d_deviation_visible_vs_not", "roc_auc_deviation_for_OIS_visible"]].to_markdown(index=False, floatfmt=".4f"), "",
        "## CISS ablation", "",
        ablation[["metric", "n", "pearson_r", "R2", "spearman_rho", "cohen_d_deviation_visible_vs_not", "roc_auc_deviation_for_OIS_visible"]].to_markdown(index=False, floatfmt=".4f"), "",
        "## Notes", "",
        "- CISS is the paper-facing name for `IGS_main`.",
        "- OIS-based analyses use only rows with non-missing OIS.",
        "- The input has no GED column, so GED is not regenerated here.",
        "- A threshold flag is an empirical operating point, not a correctness proof.",
    ]
    (out / "internal_analysis_report.md").write_text("\n".join(report), encoding="utf-8")

    print("Internal analysis completed.")
    print(f"Full corpus rows: {len(full):,}")
    print(f"OIS-compatible rows: {len(ois):,}")
    print(f"Output directory: {out.resolve()}")
    print("\nBlind-spot headline:\n")
    print(b0.to_string(index=False))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Analyze frozen matched-control comparisons, without tuning the metrics.

Pilot estimates are descriptive only. Do not insert them as main manuscript
results or report them as independent validation without the full corpus.
"""
from __future__ import annotations

import argparse
import csv
import json
from collections import Counter
from pathlib import Path

METRICS = ("SIS", "CISS", "GSS", "EJS", "GES", "GED")
COMPARISONS = (
    ("cross_stage", "compiler_benign_cross_stage", "compiled_mutant_cross_stage"),
    ("stage_aligned", "compiler_benign_stage_aligned", "compiled_mutant_stage_aligned"),
)


def read_rows(path: Path):
    with path.open("r", encoding="utf-8", newline="") as file:
        rows = list(csv.DictReader(file))
    if not rows or not any(r.get("case_type") for r in rows):
        raise RuntimeError("No executed experiment rows. Do not infer results")
    return rows


def score_of(row, metric):
    if row.get("metric_status") != "COMPLETED":
        return None
    try:
        return float(row["score_" + metric])
    except (KeyError, TypeError, ValueError):
        return None


def transformed_purity(rows):
    c = Counter(row["case_type"] for row in rows)
    summary = {
        "counts_by_case_type": dict(c),
        "behavior_mismatch_controls": sum(
            row["case_type"].startswith("compiler_benign") and
            row.get("observationally_equivalent_1e_8") == "False"
            for row in rows),
        "representation_changed_controls": sum(
            row["case_type"].startswith("compiler_benign") and
            row.get("circuit_representation_changed") == "True"
            for row in rows),
        "metric_complete_rows": sum(r.get("metric_status") == "COMPLETED" for r in rows),
        "metric_error_rows": sum(r.get("metric_status") == "ERROR" for r in rows),
    }
    return summary


def auc_between(neg, pos):
    """Mann-Whitney AUC. The score values are deviations (large = detected)."""
    import numpy as np
    from scipy.stats import rankdata
    if len(neg) == 0 or len(pos) == 0:
        return None
    values = np.array(neg + pos, dtype=float)
    ranks = rankdata(values, method="average")
    k = len(pos)
    wins = ranks[len(neg):].sum() - k * (k + 1) / 2
    return float(wins / (len(neg) * k))


def calibrated_operating_point(rows, metric, benign_type, mutant_type,
                               alpha=0.10, split_seed=42, n_splits=500):
    """Calculate held-out sensitivity to behavior-changing mutants, grouped by algorithm.

    Control score >= 0 is required; the upper deviation percentile sets a
    strict > cutoff. Tie rates can mean achieved FPR is less than target.
    Each random split keeps all variants, controls and mutants of one algorithm
    in the same half. No threshold is chosen using held-out outcomes.
    """
    import numpy as np
    candidates = [r for r in rows if r["case_type"] in (benign_type, mutant_type) and
                  score_of(r, metric) is not None]
    groups = sorted({r["algorithm_id"] for r in candidates})
    if len(groups) < 6:
        return {"status": "INSUFFICIENT_ALGORITHM_GROUPS", "n_groups": len(groups)}
    rng = np.random.default_rng(split_seed)
    output = []
    for _ in range(n_splits):
        perm = rng.permutation(groups)
        train_ids = set(perm[:len(groups)//2]); test_ids = set(perm[len(groups)//2:])
        train_neg = [1 - score_of(r, metric) for r in candidates
                     if r["case_type"] == benign_type and r["algorithm_id"] in train_ids]
        test_neg = [1 - score_of(r, metric) for r in candidates
                    if r["case_type"] == benign_type and r["algorithm_id"] in test_ids]
        test_pos = [1 - score_of(r, metric) for r in candidates
                    if r["case_type"] == mutant_type and r["algorithm_id"] in test_ids
                    and r["behavioral_change_at_0_95"] == "True"]
        if min(len(train_neg),len(test_neg),len(test_pos)) == 0:
            continue
        cutoff = float(np.quantile(train_neg, 1 - alpha, method="higher"))
        output.append({
            "fpr": sum(x > cutoff for x in test_neg) / len(test_neg),
            "tpr": sum(x > cutoff for x in test_pos) / len(test_pos),
            "cutoff": cutoff,
            "controls_train": len(train_neg),
            "controls_test": len(test_neg),
            "positive_mutants_test": len(test_pos),
        })
    if len(output) < 30:
        return {"status": "INSUFFICIENT_VALID_SPLITS", "n_splits":len(output)}
    return {
        "status": "DESCRIPTIVE_PILOT_ONLY",
        "n_algorithm_groups":len(groups),
        "n_splits":len(output),
        "target_fpr":alpha,
        "held_out_fpr_mean":sum(z["fpr"] for z in output)/len(output),
        "held_out_sensitivity_mean":sum(z["tpr"] for z in output)/len(output),
        "held_out_sensitivity_q05":float(np.quantile([z["tpr"] for z in output], .05)),
        "held_out_sensitivity_q95":float(np.quantile([z["tpr"] for z in output], .95)),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    rows = read_rows(args.input)
    report = {"status":"DESCRIPTIVE_PILOT_ONLY", "quality":transformed_purity(rows),
              "comparisons":{}}
    for label, benign, mutant in COMPARISONS:
        report["comparisons"][label] = {}
        for metric in METRICS:
            controls = [1-score_of(r,metric) for r in rows
                        if r["case_type"] == benign and score_of(r,metric) is not None]
            positives = [1-score_of(r,metric) for r in rows
                         if r["case_type"] == mutant and score_of(r,metric) is not None
                         and r["behavioral_change_at_0_95"] == "True"]
            report["comparisons"][label][metric] = {
                "n_controls":len(controls), "n_behavior_changing_mutants":len(positives),
                "auc_behavior_change_versus_benign":auc_between(controls,positives),
                "calibrated":calibrated_operating_point(rows,metric,benign,mutant),
            }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print(json.dumps({"quality":report["quality"], "status":report["status"]},indent=2))

if __name__ == "__main__":
    main()

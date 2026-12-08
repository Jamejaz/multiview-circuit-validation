"""Staged screening rule on full_metric_corpus.csv (no new simulation).

  Stage 1 (SIS):  if SIS < 0.95    -> flag, stop
  Stage 2 (CISS): elif IGS < 0.95  -> flag, stop
  Stage 3 (OIS):  else run OIS     -> flag if OIS < 0.95

Reference label: OIS < 0.95. Because Stage 3 uses OIS, recall against this
label is 1 by construction. The script reports:
  1. the share of mutants resolved before OIS is run (cost saving);
  2. per-stage precision of SIS and CISS flags against OIS.

Outputs: table_staged_pipeline_summary.csv, table_staged_pipeline_precision.csv

Usage: python staged_screening.py
"""

import os
import pandas as pd
import numpy as np

OUTPUT_DIR = r"results"
CORPUS_PATH = os.path.join(OUTPUT_DIR, "full_metric_corpus.csv")

THRESHOLD = 0.95


def run_staged_pipeline(df):
    """Apply the three-stage decision rule to every OIS-compatible mutant."""
    df = df.dropna(subset=["OIS"]).copy()  # only mutants where OIS was computed

    df["true_anomaly"] = df["OIS"] < THRESHOLD          # ground truth
    df["sis_flag"] = df["SIS"] < THRESHOLD
    df["igs_flag"] = df["IGS_main"] < THRESHOLD
    df["ois_flag"] = df["OIS"] < THRESHOLD

    def stage_reached(row):
        if row["sis_flag"]:
            return "stage1_SIS"
        elif row["igs_flag"]:
            return "stage2_IGS"
        else:
            return "stage3_OIS"

    df["resolved_at"] = df.apply(stage_reached, axis=1)

    def pipeline_decision(row):
        if row["resolved_at"] == "stage1_SIS":
            return True   # SIS said anomalous -> pipeline stops, flags anomalous
        elif row["resolved_at"] == "stage2_IGS":
            return True   # IGS said anomalous -> pipeline stops, flags anomalous
        else:
            return row["ois_flag"]   # falls through to OIS, which is authoritative

    df["pipeline_flag"] = df.apply(pipeline_decision, axis=1)
    return df


def summarize(df):
    n_total = len(df)
    print("=" * 70)
    print(f"STAGED PIPELINE ANALYSIS  (n = {n_total} OIS-compatible mutants)")
    print("=" * 70)

    counts = df["resolved_at"].value_counts().reindex(
        ["stage1_SIS", "stage2_IGS", "stage3_OIS"], fill_value=0)
    pct = (counts / n_total * 100).round(2)

    avoided_ois = counts["stage1_SIS"] + counts["stage2_IGS"]
    avoided_ois_pct = round(avoided_ois / n_total * 100, 2)

    summary_rows = []
    for stage in ["stage1_SIS", "stage2_IGS", "stage3_OIS"]:
        summary_rows.append({
            "stage": stage,
            "n_resolved_here": int(counts[stage]),
            "pct_of_total": pct[stage],
        })
    summary_df = pd.DataFrame(summary_rows)
    summary_df.to_csv(os.path.join(OUTPUT_DIR, "table_staged_pipeline_summary.csv"),
                       index=False)

    print("\nStage resolution breakdown:")
    print(summary_df.to_string(index=False))
    print(f"\nCOST SAVINGS: {avoided_ois} of {n_total} mutants "
          f"({avoided_ois_pct}%) were resolved WITHOUT running OIS "
          f"(stopped at Stage 1 or Stage 2).")
    print(f"Only {counts['stage3_OIS']} of {n_total} "
          f"({pct['stage3_OIS']}%) required the expensive OIS simulation step.")

    recall = (df["pipeline_flag"] & df["true_anomaly"]).sum() / df["true_anomaly"].sum()
    print(f"\nPipeline recall vs. OIS ground truth: {recall:.4f} "
          "(mathematically 1.0 by construction, since Stage 3 always runs OIS "
          "as the final tiebreaker -- report this as a design property: the "
          "pipeline trades zero detection power for the cost savings above).")

    prec_rows = []
    for stage, label in [("stage1_SIS", "Stage 1 (SIS) flags"),
                         ("stage2_IGS", "Stage 2 (IGS) flags")]:
        sub = df[df["resolved_at"] == stage]
        if len(sub) == 0:
            continue
        precision = sub["true_anomaly"].mean()
        prec_rows.append({
            "stage": label,
            "n_flagged": len(sub),
            "pct_OIS_agrees_anomalous": round(precision * 100, 2),
            "pct_OIS_says_actually_clean": round((1 - precision) * 100, 2),
        })
    prec_df = pd.DataFrame(prec_rows)
    prec_df.to_csv(os.path.join(OUTPUT_DIR, "table_staged_pipeline_precision.csv"),
                    index=False)

    print("\nPer-stage precision (does OIS agree with the early anomalous call?):")
    print(prec_df.to_string(index=False))
    print("\nInterpretation: a lower 'pct_OIS_agrees_anomalous' means that stage's")
    print("early flag is often behaviorally harmless (structural/interaction change")
    print("without OIS-detectable output deviation) -- i.e. a false alarm relative")
    print("to the behavioral ground truth, even though it is a correct detection of")
    print("a deviation at that representational level.")

    return summary_df, prec_df, avoided_ois_pct, recall


if __name__ == "__main__":
    df = pd.read_csv(CORPUS_PATH)
    staged = run_staged_pipeline(df)
    summarize(staged)
    print("\nDone. See table_staged_pipeline_summary.csv and "
          "table_staged_pipeline_precision.csv")
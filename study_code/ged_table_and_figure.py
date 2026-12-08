"""Adds GED to the severity-stratified reliability table and redraws the
baseline bar chart. Reads full_metric_corpus.csv and ged_baseline_corpus.csv.
"""

import os
import numpy as np
import pandas as pd
from scipy.stats import pearsonr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# INPUT = OUTPUT folder (same one the other scripts use)
OUTPUT_DIR = r"results"

CORPUS_PATH = os.path.join(OUTPUT_DIR, "full_metric_corpus.csv")
GED_PATH = os.path.join(OUTPUT_DIR, "ged_baseline_corpus.csv")
IMAGES_DIR = os.path.join(OUTPUT_DIR, "images")
os.makedirs(IMAGES_DIR, exist_ok=True)

SEVERITIES = [0.1, 0.3, 0.6]


def load_merged():
    main = pd.read_csv(CORPUS_PATH)
    ged = pd.read_csv(GED_PATH)
    keep = ["name", "anomaly", "severity", "SIS", "GSD_baseline",
            "EJS_baseline", "GES_baseline", "IGS_main", "OIS"]
    keep = [c for c in keep if c in main.columns]
    merged = ged.merge(main[keep], on=["name", "anomaly", "severity"], how="inner")
    merged = merged.dropna(subset=["OIS"])
    return merged


def part1_severity_table(merged):
    print("=" * 68)
    print("PART 1 -- Pearson r vs continuous OIS, by severity")
    print("(GED row is the new one for Table XVI; others should match paper)")
    print("=" * 68)

    metrics = {
        "SIS": "SIS",
        "GSD_baseline": "Global Structural Distance",
        "EJS_baseline": "Edge-Jaccard Similarity",
        "GED_baseline": "Graph Edit Distance",         # <-- NEW ROW
        "GES_baseline": "Gate-Sequence Edit Sim.",
        "IGS_main": "IGS (main)",
    }

    header = f"{'Metric':30s}" + "".join(f"  Sev {s}" for s in SEVERITIES)
    print(header)
    print("-" * len(header))
    for col, label in metrics.items():
        if col not in merged.columns:
            continue
        vals = []
        for s in SEVERITIES:
            sub = merged[merged["severity"] == s].dropna(subset=[col, "OIS"])
            if len(sub) > 2 and sub[col].nunique() > 1:
                r, _ = pearsonr(sub[col], sub["OIS"])
                vals.append(f"{r:6.3f}")
            else:
                vals.append("   -- ")
        print(f"{label:30s}" + "".join(f"  {v}" for v in vals))

    print("\nPaste the GED row into Table XVI in this order: "
          "Sev 0.1, Sev 0.3, Sev 0.6.")


def part2_barplot(merged):
    print("\n" + "=" * 68)
    print("PART 2 -- regenerating baseline bar chart WITH GED")
    print("=" * 68)

    order = [
        ("SIS", "SIS"),
        ("GSD_baseline", "Global\nStructural\nDistance"),
        ("EJS_baseline", "Edge-Jaccard\n(unreliable*)"),
        ("GED_baseline", "Graph Edit\nDistance"),        # <-- NEW BAR
        ("GES_baseline", "Gate-Sequence\nEdit Similarity"),
        ("IGS_main", "IGS\n(main)"),
    ]
    labels, values, colors = [], [], []
    palette = {
        "SIS": "#7f7f7f", "GSD_baseline": "#9e9e9e", "EJS_baseline": "#d4a017",
        "GED_baseline": "#6a51a3", "GES_baseline": "#3b6fb0", "IGS_main": "#c0392b",
    }
    for col, lab in order:
        if col not in merged.columns:
            continue
        sub = merged.dropna(subset=[col, "OIS"])
        r, _ = pearsonr(sub[col], sub["OIS"])
        labels.append(lab)
        values.append(r)
        colors.append(palette[col])

    fig, ax = plt.subplots(figsize=(8, 5))
    bars = ax.bar(labels, values, color=colors, edgecolor="black", linewidth=0.6)
    for b, v in zip(bars, values):
        ax.text(b.get_x() + b.get_width() / 2,
                v + (0.008 if v >= 0 else -0.02),
                f"{v:.3f}", ha="center",
                va="bottom" if v >= 0 else "top", fontsize=10, fontweight="bold")
    ax.axhline(0, color="black", linewidth=0.8)
    ax.set_ylabel("Pearson $r$ vs. continuous OIS")
    ax.set_title("Correlation with Behavioral Deviation (OIS)\n"
                 "SIS, IGS, and Four Independent Baselines")
    ax.set_ylim(min(min(values) - 0.05, -0.10), max(values) + 0.06)
    ax.grid(axis="y", alpha=0.3)
    plt.tight_layout()

    out = os.path.join(IMAGES_DIR, "baseline_validation_barplot_with_ged.png")
    fig.savefig(out, dpi=200)
    print("Saved:", out)
    print("In Main.tex, update the Fig. 9 \\includegraphics to point at this file.")


if __name__ == "__main__":
    merged = load_merged()
    print(f"Merged OIS-compatible instances: {len(merged)}")
    part1_severity_table(merged)
    part2_barplot(merged)
    print("\nDone.")
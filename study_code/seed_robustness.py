"""Mutation-seed robustness.

Re-runs mutation generation and SIS, CISS and OIS for five seeds and reports
whether the aggregate results are stable. All functions are imported from
mutation_pipeline.py; no metric is redefined here.

Usage: python seed_robustness.py
Output: multi_seed_summary.csv and a printed stability table.
"""

import os
import random
import importlib
import numpy as np
import pandas as pd
from scipy.stats import pearsonr

# Import the mutation pipeline.
P = importlib.import_module("mutation_pipeline")

# Reuse everything, unchanged
load_filtered_circuits          = P.load_filtered_circuits
inject_severity                 = P.inject_severity
compute_sis                     = P.compute_sis
compute_igsl_generic            = P.compute_igsl_generic
compute_ois                     = P.compute_ois
build_labeled_interaction_graph = P.build_labeled_interaction_graph
ANOMALY_TYPES                   = P.ANOMALY_TYPES
MAIN_WEIGHTS                    = P.MAIN_WEIGHTS
SEVERITY_LEVELS                 = P.SEVERITY_LEVELS
DETECTION_THRESHOLD             = P.DETECTION_THRESHOLD

# Paths: inherited from the pipeline, with explicit fallback to the same values
ROOT_FOLDER = getattr(P, "ROOT_FOLDER",
    r"data/QASMBench")
OUTPUT_DIR = getattr(P, "OUTPUT_DIR",
    r"results")
os.makedirs(OUTPUT_DIR, exist_ok=True)

# Seeds 40 to 44. Seed 42 is the main seed of the primary corpus and serves as
# a reproduction check.
SEEDS = [40, 41, 42, 43, 44]


def run_one_seed(circuits, seed):
    """Re-generate mutants and metrics for all circuits under one seed."""
    random.seed(seed)
    np.random.seed(seed)

    rows = []
    for name, ref, size_cat, corpus_tag in circuits:
        ref_graph = build_labeled_interaction_graph(ref, use_unitary=True)
        cache_by_anom = {}
        for anom in ANOMALY_TYPES:
            for sev in SEVERITY_LEVELS:
                test = inject_severity(ref, anom, sev)
                cache = cache_by_anom.setdefault(anom, {})
                try:
                    sis = compute_sis(ref, test)
                    igs = compute_igsl_generic(ref, test, MAIN_WEIGHTS, True, ref_graph)
                    ois = compute_ois(ref, test, cache)   # None if >14 qubits
                except Exception as e:
                    print(f"  ! {name}/{anom}/{sev}: {e}")
                    continue
                rows.append({"name": name, "anomaly": anom, "severity": sev,
                             "SIS": sis, "IGS": igs, "OIS": ois})
    return pd.DataFrame(rows)


def headline_numbers(df, seed):
    """Compute the paper's headline stats for one seed's corpus."""
    ois = df.dropna(subset=["OIS"]).copy()
    blind = ois[ois["SIS"] >= DETECTION_THRESHOLD]
    n_blind = len(blind)
    ois_det = (blind["OIS"] < DETECTION_THRESHOLD).mean() * 100 if n_blind else np.nan
    igs_det = (blind["IGS"] < DETECTION_THRESHOLD).mean() * 100 if n_blind else np.nan
    if len(ois) > 2:
        r_igs_ois, _ = pearsonr(ois["IGS"], ois["OIS"])
        r_sis_ois, _ = pearsonr(ois["SIS"], ois["OIS"])
    else:
        r_igs_ois = r_sis_ois = np.nan
    return {
        "seed": seed,
        "ois_mutants": len(ois),
        "blind_spots": n_blind,
        "IGS_detect_pct": round(igs_det, 2),
        "OIS_detect_pct": round(ois_det, 2),
        "r_IGS_OIS": round(r_igs_ois, 4),
        "r_SIS_OIS": round(r_sis_ois, 4),
    }


if __name__ == "__main__":
    print("Loading circuits once (same filtered set for every seed)...")
    circuits = load_filtered_circuits(ROOT_FOLDER)
    print(f"Loaded {len(circuits)} circuits. Running seeds: {SEEDS}\n")

    summary = []
    for seed in SEEDS:
        print(f"=== SEED {seed} ===")
        df = run_one_seed(circuits, seed)
        h = headline_numbers(df, seed)
        summary.append(h)
        print(f"  blind spots={h['blind_spots']}, "
              f"IGS={h['IGS_detect_pct']}%, OIS={h['OIS_detect_pct']}%, "
              f"r(IGS,OIS)={h['r_IGS_OIS']}\n")

    sdf = pd.DataFrame(summary)
    sdf.to_csv(os.path.join(OUTPUT_DIR, "multi_seed_summary.csv"), index=False)

    print("=" * 60)
    print("MULTI-SEED SUMMARY")
    print("=" * 60)
    print(sdf.to_string(index=False))

    print("\nStability across seeds (mean +/- std | min..max):")
    for col in ["blind_spots", "IGS_detect_pct", "OIS_detect_pct", "r_IGS_OIS", "r_SIS_OIS"]:
        v = sdf[col].astype(float)
        print(f"  {col:16s}: {v.mean():.3f} +/- {v.std():.3f}  "
              f"| {v.min():.3f}..{v.max():.3f}")

    print("\nInterpretation: small std across seeds => results are NOT an artifact "
          "of seed 42. Report the mean +/- std in the paper.")
"""Approximate graph-edit similarity (GED) baseline.

GED is computed by bipartite matching (Riesen and Bunke, 2009) on the same
labeled interaction graphs used by CISS (IGS-L). It does not reuse the CISS
components; it solves a separate assignment problem.

1. Imports the graph builder, mutation injector and circuit loader from
   mutation_pipeline.py.
2. Regenerates the mutants with seed 42 and the same loop order, so rows match
   full_metric_corpus.csv on (name, anomaly, severity).
3. Computes GED similarity and the runtime of GED and GES for every mutant.
4. Merges with full_metric_corpus.csv and computes Pearson r, R^2, Spearman rho
   and Cohen's d, pooled and per operator.

Outputs: ged_baseline_corpus.csv, table_ged_pooled.csv,
table_ged_by_operator.csv, table_runtime_comparison.csv

Usage: python ged_baseline.py (requires results/full_metric_corpus.csv)
"""

import os
import time
import random
import importlib
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.stats import pearsonr, spearmanr

# Import the pipeline (module name = filename without .py)
P = importlib.import_module("mutation_pipeline")

load_filtered_circuits           = P.load_filtered_circuits
inject_severity                  = P.inject_severity
build_labeled_interaction_graph  = P.build_labeled_interaction_graph
graph_to_feature_matrix          = P.graph_to_feature_matrix
compute_gate_sequence_edit_similarity = P.compute_gate_sequence_edit_similarity
ANOMALY_TYPES                    = P.ANOMALY_TYPES
SEVERITY_LEVELS                  = P.SEVERITY_LEVELS
DETECTION_THRESHOLD              = P.DETECTION_THRESHOLD

ROOT_FOLDER = getattr(P, "ROOT_FOLDER",
    r"data/QASMBench")
OUTPUT_DIR = getattr(P, "OUTPUT_DIR",
    r"results")
os.makedirs(OUTPUT_DIR, exist_ok=True)

RANDOM_SEED = 42          # matches the main corpus so rows line up exactly
GED_ALPHA = 0.5           # equal weight: node-substitution cost vs edge-mismatch cost

GED_PATH = os.path.join(OUTPUT_DIR, "ged_baseline_corpus.csv")
CORPUS_PATH = os.path.join(OUTPUT_DIR, "full_metric_corpus.csv")


# Bipartite-approximate Graph Edit Distance (Riesen & Bunke, 2009)
def compute_bipartite_ged_similarity(G_ref, G_test, alpha=GED_ALPHA):
    """Returns a similarity score in [0,1]: 1 = identical, 0 = maximally
    different. Uses the standard bipartite GED approximation: build an
    (n_ref+n_test) square cost matrix (substitution / deletion / insertion),
    solve via the Hungarian algorithm, then add an edge-mismatch penalty
    based on the resulting node mapping."""
    nodes_ref = sorted(G_ref.nodes())
    nodes_test = sorted(G_test.nodes())
    n_r, n_t = len(nodes_ref), len(nodes_test)

    if n_r == 0 and n_t == 0:
        return 1.0
    if n_r == 0 or n_t == 0:
        return 0.0

    F_ref = graph_to_feature_matrix(G_ref)
    F_test = graph_to_feature_matrix(G_test)
    d = F_ref.shape[1] if F_ref.ndim == 2 else 1

    scale = max(np.max(np.abs(F_ref)) if F_ref.size else 0.0,
                np.max(np.abs(F_test)) if F_test.size else 0.0, 1e-9)

    # node-level bipartite cost matrix (standard Riesen & Bunke layout)
    size = n_r + n_t
    INF = 1e6
    C = np.full((size, size), INF)

    # substitution block (top-left n_r x n_t)
    for i in range(n_r):
        for j in range(n_t):
            sub_cost = float(np.sum(np.abs(F_ref[i] - F_test[j])) / (scale * d))
            C[i, j] = min(sub_cost, 1.0)

    # deletion block (top-right n_r x n_r, diagonal only)
    for i in range(n_r):
        del_cost = float(np.sum(np.abs(F_ref[i])) / (scale * d))
        C[i, n_t + i] = min(del_cost, 1.0)

    # insertion block (bottom-left n_t x n_t, diagonal only)
    for j in range(n_t):
        ins_cost = float(np.sum(np.abs(F_test[j])) / (scale * d))
        C[n_r + j, j] = min(ins_cost, 1.0)

    # dummy-to-dummy block (bottom-right) = 0
    C[n_r:, n_t:] = 0.0

    row_ind, col_ind = linear_sum_assignment(C)
    node_cost = float(C[row_ind, col_ind].sum())
    node_cost_norm = node_cost / max(size, 1)

    # edge-mismatch penalty using the induced real-to-real mapping
    mapping = {}
    for r, c in zip(row_ind, col_ind):
        if r < n_r and c < n_t:
            mapping[nodes_ref[r]] = nodes_test[c]

    edges_ref = set(G_ref.edges())
    edges_test = set(G_test.edges())
    mapped_ref_edges = set()
    for (a, b) in edges_ref:
        if a in mapping and b in mapping:
            mapped_ref_edges.add((mapping[a], mapping[b]))

    mismatched = len(mapped_ref_edges.symmetric_difference(edges_test))
    denom = len(edges_ref) + len(edges_test) + 1e-9
    edge_cost_norm = mismatched / denom

    total_cost = alpha * node_cost_norm + (1 - alpha) * edge_cost_norm
    similarity = 1.0 - min(max(total_cost, 0.0), 1.0)
    return round(float(similarity), 6)


# =============================================================================
# Corpus generation (same seed, same loop order as the main pipeline, so
# rows key-match full_metric_corpus.csv by name/anomaly/severity)
# =============================================================================
def run_ged_corpus():
    circuits = load_filtered_circuits(ROOT_FOLDER)

    done_keys = set()
    rows = []
    if os.path.exists(GED_PATH):
        prev = pd.read_csv(GED_PATH)
        rows = prev.to_dict("records")
        done_keys = set(zip(prev["name"], prev["anomaly"], prev["severity"]))
        print(f"Resuming: {len(done_keys)} (name,anomaly,severity) rows already done")

    random.seed(RANDOM_SEED)
    np.random.seed(RANDOM_SEED)

    for entry in circuits:
        name, ref = entry[0], entry[1]
        ref_graph = build_labeled_interaction_graph(ref, use_unitary=True)

        for anom in ANOMALY_TYPES:
            for sev in SEVERITY_LEVELS:
                test = inject_severity(ref, anom, sev)   # same RNG draw order as main pipeline
                key = (name, anom, sev)
                if key in done_keys:
                    continue
                try:
                    t0 = time.perf_counter()
                    test_graph = build_labeled_interaction_graph(test, use_unitary=True)
                    ged_sim = compute_bipartite_ged_similarity(ref_graph, test_graph)
                    t1 = time.perf_counter()
                    ges_sim = compute_gate_sequence_edit_similarity(ref, test)
                    t2 = time.perf_counter()
                except Exception as e:
                    print(f"  ! {name}/{anom}/{sev}: {e}")
                    continue

                rows.append({
                    "name": name, "anomaly": anom, "severity": sev,
                    "GED_baseline": ged_sim,
                    "GED_runtime_ms": round((t1 - t0) * 1000, 4),
                    "GES_runtime_ms": round((t2 - t1) * 1000, 4),
                })

        pd.DataFrame(rows).to_csv(GED_PATH, index=False)

    df = pd.DataFrame(rows)
    print(f"Saved GED baseline corpus: {len(df)} rows -> {GED_PATH}")
    return df


# Correlation battery (mirrors the continuous_validation_battery)
def continuous_validation_battery(df, candidate_cols, target_col="OIS"):
    results = []
    for col in candidate_cols:
        sub = df.dropna(subset=[col, target_col])
        if len(sub) < 10:
            continue
        x = sub[col].values.astype(float)
        y = sub[target_col].values.astype(float)
        r, p_r = pearsonr(x, y)
        rho, p_rho = spearmanr(x, y)
        q1, q3 = np.quantile(y, [0.25, 0.75])
        deviant = x[y <= q1]
        similar = x[y >= q3]
        if len(deviant) > 1 and len(similar) > 1:
            pooled_sd = np.sqrt(
                ((len(deviant) - 1) * deviant.var() + (len(similar) - 1) * similar.var())
                / (len(deviant) + len(similar) - 2))
            cohend = (similar.mean() - deviant.mean()) / pooled_sd if pooled_sd > 0 else np.nan
        else:
            cohend = np.nan
        results.append({
            "Metric": col, "n": len(sub),
            "Pearson_r": round(r, 4), "Pearson_p": p_r,
            "R_squared": round(r ** 2, 4),
            "Spearman_rho": round(rho, 4), "Spearman_p": p_rho,
            "Cohens_d": round(cohend, 4) if not np.isnan(cohend) else np.nan,
        })
    return pd.DataFrame(results)


def run_analysis(merged):
    cols = ["SIS", "IGS_main", "GES_baseline", "GED_baseline"]

    pooled = continuous_validation_battery(merged, cols)
    pooled.to_csv(os.path.join(OUTPUT_DIR, "table_ged_pooled.csv"), index=False)
    print("\n=== POOLED: SIS vs IGS vs GES vs GED (new) ===")
    print(pooled.to_string(index=False))

    rows = []
    for op in sorted(merged["anomaly"].unique()):
        sub = merged[merged["anomaly"] == op]
        t = continuous_validation_battery(sub, cols)
        t["operator"] = op
        rows.append(t)
    by_op = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
    by_op.to_csv(os.path.join(OUTPUT_DIR, "table_ged_by_operator.csv"), index=False)
    print("\n=== BY OPERATOR: SIS vs IGS vs GES vs GED (new) ===")
    print(by_op.to_string(index=False))

    rt = merged[["GED_runtime_ms", "GES_runtime_ms"]].agg(["mean", "std", "median"])
    rt.to_csv(os.path.join(OUTPUT_DIR, "table_runtime_comparison.csv"))
    print("\n=== RUNTIME (ms) per instance: GED vs GES ===")
    print(rt.to_string())


if __name__ == "__main__":
    print("Building GED baseline corpus (reusing IGS's own interaction graphs)...")
    ged_df = run_ged_corpus()

    print("\nMerging with full_metric_corpus.csv ...")
    main_df = pd.read_csv(CORPUS_PATH)
    keep = ["name", "anomaly", "severity", "SIS", "IGS_main", "GES_baseline", "OIS"]
    merged = ged_df.merge(main_df[keep], on=["name", "anomaly", "severity"], how="inner")
    merged = merged.dropna(subset=["OIS"])   # OIS-compatible subset only, matches the paper's Table XV
    print(f"Merged rows (OIS-compatible subset): {len(merged)}")

    run_analysis(merged)
    print("\nDone. See:", OUTPUT_DIR)
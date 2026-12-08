"""ROC and threshold results.

Parts A and B read full_metric_corpus.csv: headline numbers, blind-spot rate
by severity, ROC AUC and threshold sensitivity. Part C re-parses the
parameterized (VQE/QAOA) circuits from the .qasm files.
"""

import os, glob
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

# PATHS
OUTPUT_DIR  = r"results"
CORPUS_PATH = os.path.join(OUTPUT_DIR, "full_metric_corpus.csv")
ROOT_FOLDER = r"data/QASMBench"

DETECTION_THRESHOLD = 0.95
SEVERITY_LEVELS = [0.1, 0.3, 0.6]
PARAM_KEYWORDS = ["qaoa", "vqe", "ansatz", "variational", "vqc", "uccsd"]
MAX_QUBITS_STRUCT, MAX_GATES = 40, 2000
PRE_EXEC_METRICS = ["SIS", "GSD_baseline", "EJS_baseline", "GES_baseline",
                    "IGS_main", "IGS_topology_only"]
os.makedirs(OUTPUT_DIR, exist_ok=True)


# PART A: authoritative numbers
def part_a(df):
    print("="*70, "\nPART A -- AUTHORITATIVE NUMBERS\n", "="*70, sep="")
    ois = df.dropna(subset=["OIS"]).copy()
    blind = ois[ois["SIS"] >= DETECTION_THRESHOLD]
    n = len(blind)
    ois_det = int((blind["OIS"] < 0.95).sum())
    igs_det = int((blind["IGS_main"] < 0.95).sum())
    h = {
        "full_corpus_mutants": len(df),
        "full_corpus_circuits": df["name"].nunique(),
        "ois_evaluated_mutants": len(ois),
        "ois_evaluated_circuits": ois["name"].nunique(),
        "blind_spots_SIS_ge_0.95": n,
        "OIS_detected_in_blind": ois_det,
        "OIS_detection_rate_pct": round(100*ois_det/n, 2),
        "IGS_detected_in_blind": igs_det,
        "IGS_detection_rate_pct": round(100*igs_det/n, 2),
        "frac_OIS_below_0.95_pct": round(100*(ois["OIS"]<0.95).mean(), 2),
    }
    out = pd.DataFrame([h]).T.reset_index(); out.columns = ["quantity", "value"]
    out.to_csv(os.path.join(OUTPUT_DIR, "authoritative_headline_numbers.csv"), index=False)
    print(out.to_string(index=False))

    rows = []
    for s in SEVERITY_LEVELS:
        b = blind[blind["severity"] == s]
        rows.append({"severity": s, "blind_spots": len(b),
                     "IGS_detected": int((b["IGS_main"]<0.95).sum()),
                     "OIS_detected": int((b["OIS"]<0.95).sum()),
                     "IGS_pct": round(100*(b["IGS_main"]<0.95).mean(), 2) if len(b) else np.nan,
                     "OIS_pct": round(100*(b["OIS"]<0.95).mean(), 2) if len(b) else np.nan})
    sev = pd.DataFrame(rows)
    sev.to_csv(os.path.join(OUTPUT_DIR, "authoritative_blindspot_by_severity.csv"), index=False)
    print("\nBy severity:\n", sev.to_string(index=False))
    print(f"\nNOTE: this corpus = {n}/{h['OIS_detection_rate_pct']}/{h['IGS_detection_rate_pct']}.")


# PART B: ROC-AUC + threshold sweep
def part_b(df):
    print("\n" + "="*70, "\nPART B -- ROC-AUC + THRESHOLD SWEEP\n", "="*70, sep="")
    ois = df.dropna(subset=["OIS"]).copy()
    base = (ois["OIS"] < 0.95).mean()
    rows = []
    for col in PRE_EXEC_METRICS:
        s = ois.dropna(subset=[col])
        yy = (s["OIS"] < 0.95).astype(int)
        if yy.nunique() < 2:
            rows.append({"Metric": col, "n": len(s), "ROC_AUC": np.nan}); continue
        rows.append({"Metric": col, "n": len(s),
                     "ROC_AUC": round(roc_auc_score(yy, 1.0 - s[col].values), 4)})
    roc = pd.DataFrame(rows)
    roc.to_csv(os.path.join(OUTPUT_DIR, "table_roc_auc.csv"), index=False)
    print(f"\nROC-AUC (label OIS<0.95, positive base rate {base:.3f}):")
    print(roc.to_string(index=False))

    rows = []
    for thr in [0.90, 0.95, 0.99]:
        b = ois[ois["SIS"] >= thr]
        rows.append({"threshold": thr, "blind_spots": len(b),
                     "IGS_pct": round(100*(b["IGS_main"]<thr).mean(), 1) if len(b) else np.nan,
                     "OIS_pct": round(100*(b["OIS"]<thr).mean(), 1) if len(b) else np.nan})
    sweep = pd.DataFrame(rows)
    sweep.to_csv(os.path.join(OUTPUT_DIR, "table_threshold_sensitivity.csv"), index=False)
    print("\nThreshold sweep:\n", sweep.to_string(index=False))


# PART C: repair parameterized circuits
def _try_load(path):
    try:
        from qiskit import qasm2
        return qasm2.load(path, custom_instructions=list(qasm2.LEGACY_CUSTOM_INSTRUCTIONS),
                          strict=False), "qasm2", ""
    except Exception as e1:
        try:
            from qiskit import qasm3
            return qasm3.load(path), "qasm3", ""
        except Exception as e2:
            try:
                from qiskit import qasm2
                with open(path, encoding="utf-8", errors="ignore") as f:
                    txt = f.read().replace(';;', ';')
                return qasm2.loads(txt, custom_instructions=list(qasm2.LEGACY_CUSTOM_INSTRUCTIONS),
                                   strict=False), "repaired", ""
            except Exception as e3:
                return None, "", f"{e1} || {e2} || {e3}"


def part_c(root):
    print("\n" + "="*70, "\nPART C -- REPAIR PARAMETERIZED CIRCUITS\n", "="*70, sep="")
    if not os.path.isdir(root):
        print(f"ROOT_FOLDER not found: {root}\nSkip Part C.")
        return
    paths = [p for p in glob.glob(os.path.join(root, "**", "*.qasm"), recursive=True)
             if any(k in os.path.basename(p).lower() for k in PARAM_KEYWORDS)]
    print(f"{len(paths)} parameterized files found.")
    rows, rec = [], 0
    for p in sorted(paths):
        qc, method, err = _try_load(p)
        if qc is None:
            rows.append({"name": os.path.basename(p), "recovered": False,
                         "qubits": None, "gates": None, "within_filter": None,
                         "error": err[:200]}); continue
        nq, ng = qc.num_qubits, len(qc.data)
        within = nq <= MAX_QUBITS_STRUCT and ng <= MAX_GATES
        rec += 1
        rows.append({"name": os.path.basename(p), "recovered": True, "method": method,
                     "qubits": nq, "gates": ng, "within_filter": bool(within), "error": ""})
    d = pd.DataFrame(rows)
    d.to_csv(os.path.join(OUTPUT_DIR, "parameterized_parse_recovery.csv"), index=False)
    usable = int(d["within_filter"].fillna(False).sum()) if len(d) else 0
    print(f"Recovered {rec}/{len(paths)}; {usable} pass the qubit/gate filter.")
    print("VERDICT:", "report as PRELIMINARY (too few)" if usable < 10
          else f"{usable} usable -> regenerate corpus over these.")


if __name__ == "__main__":
    df = pd.read_csv(CORPUS_PATH)
    part_a(df)
    part_b(df)
    part_c(ROOT_FOLDER)
    print("\nDone.")
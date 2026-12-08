"""Revision check of the exact engine (found while validating the QCEC labels).

exact_engine.exact_distribution defers a measure(q->c) when, after it, nothing touches q, nothing reads c, and no
NON-measure instruction writes c. A later measurement into the same clbit c is not checked. If that later measurement is
itself NOT deferred (its qubit is touched afterwards), it is evaluated during branching, and the deferred earlier
measurement then overwrites c at the end. Program order requires the later write to win.
This script finds every circuit of the study in which the pattern occurs (a deferred measurement followed by a
non-deferred measurement into the same clbit) and, for those, recomputes the distribution with the corrected rule."""
import sys, json
from pathlib import Path
HERE = Path(__file__).resolve(); REPO = [p for p in HERE.parents if (p / "repo_paths.py").exists()][0]
sys.path.insert(0, str(REPO)); from repo_paths import ANALYSIS, DATA
A = Path(ANALYSIS); sys.path.insert(0, str(A / "03_exact_behavior"))
import pandas as pd
from qiskit import QuantumCircuit

def deferral_sets(circ):
    qc = circ.copy().measure_all(inplace=False)
    qmap = {q: i for i, q in enumerate(qc.qubits)}; cmap = {c: i for i, c in enumerate(qc.clbits)}
    data = list(qc.data); L = len(data)
    t_after = [set() for _ in range(L + 1)]; r_after = [set() for _ in range(L + 1)]; w_after = [set() for _ in range(L + 1)]
    for i in range(L - 1, -1, -1):
        t = set(t_after[i + 1]); r = set(r_after[i + 1]); w = set(w_after[i + 1]); op = data[i].operation
        if op.name not in ("measure", "barrier", "delay"):
            t |= {qmap[q] for q in data[i].qubits}
            if data[i].clbits: w |= {cmap[c] for c in data[i].clbits}
        cond = getattr(op, "condition", None)
        if cond is not None:
            tgt = cond[0]; r |= ({cmap[tgt]} if tgt in cmap else {cmap[b] for b in tgt})
        t_after[i], r_after[i], w_after[i] = t, r, w
    old = set()
    for i, ins in enumerate(data):
        if ins.operation.name == "measure" and getattr(ins.operation, "condition", None) is None:
            q = qmap[ins.qubits[0]]; c = cmap[ins.clbits[0]]
            if q not in t_after[i + 1] and c not in r_after[i + 1] and c not in w_after[i + 1]:
                old.add(i)
    # corrected: additionally every LATER measurement into c must itself be deferred (checked from the end)
    new = set()
    for i in range(L - 1, -1, -1):
        if i in old:
            c = cmap[data[i].clbits[0]]
            later = [j for j in range(i + 1, L) if data[j].operation.name == "measure" and cmap[data[j].clbits[0]] == c]
            if all(j in new for j in later): new.add(i)
    return old, new

def affected(circ):
    old, new = deferral_sets(circ)
    return old != new

if __name__ == "__main__":
    g = pd.read_csv(A / "02_populations/population_generated.tsv", sep="\t")
    x = pd.read_csv(A / "04_cross_view/cross_view_P3.csv")
    P4 = pd.read_csv(A / "02_populations/population_semantics_controls.tsv", sep="\t")
    QB = Path(DATA) / "QASMBench"
    rows = []
    for ref_id, rp in g.drop_duplicates("reference_id")[["reference_id", "reference_path"]].values:
        rows.append(("reference", ref_id, affected(QuantumCircuit.from_qasm_file(str(QB / rp)))))
    for m, f, st in g[["mutant_id", "mutant_file", "mutation_status"]].values:
        rows.append(("mutant", m, affected(QuantumCircuit.from_qasm_file(str(A / "01_mutant_regeneration/regenerated/qasm" / f)))))
    for c in P4.control_id:
        rows.append(("control", c, affected(QuantumCircuit.from_qasm_file(str(A / "01_mutant_regeneration/controls_replay/qasm" / f"{c}.qasm")))))
    d = pd.DataFrame(rows, columns=["kind", "id", "affected"])
    d["in_P3"] = d.id.isin(set(x.mutant_id))
    d.to_csv(HERE.parents[1] / "affected_circuits.csv", index=False)
    print(d.groupby("kind").affected.agg(["sum", "size"])); print("P3 affected:", int(d[d.in_P3].affected.sum()))

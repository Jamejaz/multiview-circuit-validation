"""Prepare the RQ5 hardware circuit set from the replication package (run once, offline).

Selection (fixed before any hardware run):
  * references: the untranspiled QASMBench references that have cancelling-pair controls
    (unitary apart from final measurements), with at most MAX_QUBITS qubits and at most
    MAX_CZ CZ gates after mapping to a square lattice (Qiskit, optimization level 1, seed 1);
  * mutants: every effective single-change (first-order) mutant of these references;
  * controls: every cancelling-pair control of these references (5 pair types x 3 placements).

Every circuit is cleaned the same way: final measurements and barriers are removed and all
qubits are measured at the end. References with mid-circuit measurements are skipped; mutants
and controls identical to their reference after cleaning are excluded. Circuits are exported as
OpenQASM 2 with their original gates (no transpilation). Each exported file is re-loaded and its
exact output distribution is checked against the stored labels (OIS_ideal of the mutants,
preserved output of the controls).

Usage: python scripts/prepare_circuits.py [repository_root] [output_dir]
Defaults: the repository root two levels above this folder, and data/ of this step.
"""
import csv, glob, json, math, os, sys, warnings
import numpy as np
warnings.filterwarnings("ignore")
from qiskit import ClassicalRegister, QuantumCircuit, transpile, qasm2
from qiskit.transpiler import CouplingMap
from qiskit.quantum_info import Statevector

MAX_QUBITS, MAX_CZ = 8, 60
TAU = 0.95
_PKG = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.dirname(_PKG))
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(_PKG, "data")
CIRC = os.path.join(OUT, "circuits"); os.makedirs(CIRC, exist_ok=True)

def load(path):
    try:
        return QuantumCircuit.from_qasm_file(path)
    except Exception:
        return qasm2.load(path, custom_instructions=qasm2.LEGACY_CUSTOM_INSTRUCTIONS)

MOVED = set()
NOT_EFFECTIVE = []  # identical to the reference once every qubit is measured at the end

def clean(qc, cid=None):
    """Unitary part only, no barriers, then measure every qubit at the end.

    A measurement followed by a gate on the same qubit (for example the SWAP appended by the
    qubit-swap operator after the final measurements) is moved to the end, so that every
    hardware circuit measures each qubit exactly once, at the end. Such circuits are recorded
    in 'measure_moved'; their ideal labels are recomputed below under the same rule.
    """
    out = QuantumCircuit(qc.num_qubits)
    measured = set()
    for ins in qc.data:
        name = ins.operation.name
        qs = [qc.find_bit(q).index for q in ins.qubits]
        if name == "barrier":
            continue
        if name == "measure":
            measured.update(qs); continue
        if name == "reset" or getattr(ins.operation, "condition", None) is not None:
            raise ValueError("non-unitary operation " + name)
        if ins.clbits:
            raise ValueError("classical operation " + name)
        if measured.intersection(qs) and cid:
            MOVED.add(cid)
        out.append(ins.operation, qs)
    meas = ClassicalRegister(out.num_qubits, "meas")   # no barrier before the measurements
    out.add_register(meas)
    out.measure(range(out.num_qubits), range(out.num_qubits))
    return out

def probs(qc):
    u = qc.remove_final_measurements(inplace=False)
    return Statevector(u).probabilities()

def jsd(p, q):
    m = 0.5 * (p + q)
    def kl(a, b):
        k = a > 0
        return float(np.sum(a[k] * np.log2(a[k] / b[k])))
    return math.sqrt(max(0.0, 0.5 * kl(p, m) + 0.5 * kl(q, m)))

allq = {os.path.basename(p): p for p in glob.glob(os.path.join(ROOT, "data/QASMBench/**/*.qasm"), recursive=True)}
ctl_rows = list(csv.DictReader(open(os.path.join(ROOT, "multiview_analysis/02_populations/population_semantics_controls.tsv")), delimiter="\t"))
fo_rows = list(csv.DictReader(open(os.path.join(ROOT, "multiview_analysis/11_revision_checks/first_order/first_order_mutants.csv"))))
grid = CouplingMap.from_grid(6, 9)

refs = {}
for r in ctl_rows:
    rid = r["reference_id"][:-5]
    if "transpiled" in rid or int(r["qubits"]) > MAX_QUBITS:
        continue
    refs[rid] = r["family"]

manifest, selected, skipped = [], [], []
for rid in sorted(refs):
    qc = load(allq[rid + ".qasm"])
    try:
        ref = clean(qc, rid + "__REF")
    except ValueError as e:
        skipped.append((rid, str(e))); continue
    if rid + "__REF" in MOVED:
        skipped.append((rid, "mid-circuit measurement in the reference")); continue
    t = transpile(ref, coupling_map=grid, basis_gates=["r", "cz", "measure"], optimization_level=1, seed_transpiler=1)
    cz = t.count_ops().get("cz", 0)
    if cz > MAX_CZ:
        skipped.append((rid, f"{cz} CZ after mapping")); continue
    selected.append(rid)
    p_ref = probs(ref)
    H = -sum(x * math.log2(x) for x in p_ref if x > 1e-12)
    ref_qasm = qasm2.dumps(ref)
    def add(cid, kind, circ, extra):
        if kind != "reference" and qasm2.dumps(circ) == ref_qasm:
            NOT_EFFECTIVE.append(cid); return None
        p = probs(circ)
        ois = 1.0 - jsd(p_ref, p)
        tv = 0.5 * float(np.abs(p_ref - p).sum())
        path = os.path.join(CIRC, cid + ".qasm")
        text = qasm2.dumps(circ)
        open(path, "w").write(text)
        back = QuantumCircuit.from_qasm_str(text)
        if 0.5 * float(np.abs(probs(back) - p).sum()) > 1e-9:
            raise RuntimeError("re-loaded QASM differs: " + cid)
        row = {"circuit_id": cid, "reference": rid, "family": refs[rid], "kind": kind, "qubits": circ.num_qubits,
               "ref_entropy_bits": round(H, 4), "ref_cz_grid": cz, "ideal_OIS": round(ois, 6), "ideal_TV": tv,
               "ideal_changed": int(ois < TAU), "ideal_identical": int(tv <= 1e-9), "measure_moved": int(cid in MOVED), "qasm": "circuits/" + cid + ".qasm"}
        row.update(extra); manifest.append(row)
        return p
    add(rid + "__REF", "reference", ref, {"operator": "", "location": "", "control_type": ""})
    for r in fo_rows:
        if r["reference_id"] != rid or r["effective"] != "True":
            continue
        m = clean(load(os.path.join(ROOT, "multiview_analysis/11_revision_checks/first_order/qasm", r["mutant_id"] + ".qasm")), r["mutant_id"])
        add(r["mutant_id"], "mutant", m, {"operator": r["operator"], "location": r["location"], "control_type": "",
            "stored_OIS_ideal": r["B_ideal"], "SIS": r["score_SIS"], "CISS": r["score_CISS"], "GSS": r["score_GSS"],
            "EJS": r["score_EJS"], "GES": r["score_GES"], "GED": r["score_GED"]})
    for r in ctl_rows:
        if r["reference_id"] != rid + ".qasm":
            continue
        c = clean(load(os.path.join(ROOT, "multiview_analysis/01_mutant_regeneration/controls_replay/qasm", r["control_file"])), r["control_id"])
        add(r["control_id"], "control", c, {"operator": "", "location": r["repeat"], "control_type": r["control_type"],
            "stored_OIS_ideal": "1.0", "SIS": r["raw_SIS"], "CISS": r["raw_IGS_main"], "GSS": r["raw_GSD"],
            "EJS": r["raw_EJS"], "GES": r["raw_GES"], "GED": ""})

# checks against the stored labels
bad = [m for m in manifest if m["kind"] == "mutant" and not m["measure_moved"] and abs(float(m["stored_OIS_ideal"]) - m["ideal_OIS"]) > 1e-6]
badc = [m for m in manifest if m["kind"] == "control" and not m["ideal_identical"]]
keys = ["circuit_id", "reference", "family", "kind", "operator", "location", "control_type", "qubits", "ref_entropy_bits",
        "ref_cz_grid", "ideal_OIS", "ideal_TV", "ideal_changed", "ideal_identical", "measure_moved", "stored_OIS_ideal",
        "SIS", "CISS", "GSS", "EJS", "GES", "GED", "qasm"]
with open(os.path.join(OUT, "manifest.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore"); w.writeheader()
    for m in manifest:
        w.writerow({k: m.get(k, "") for k in keys})
summary = {"selected_references": selected, "skipped": skipped,
           "counts": {k: sum(1 for m in manifest if m["kind"] == k) for k in ("reference", "mutant", "control")},
           "mutants_ideal_changed": sum(m["ideal_changed"] for m in manifest if m["kind"] == "mutant"),
           "mutants_missed_by_SIS_and_CISS": sum(1 for m in manifest if m["kind"] == "mutant" and float(m["SIS"]) >= TAU and float(m["CISS"]) >= TAU),
           "missed_and_ideal_changed": sum(1 for m in manifest if m["kind"] == "mutant" and float(m["SIS"]) >= TAU and float(m["CISS"]) >= TAU and m["ideal_changed"]),
           "measure_moved": sorted(c for c in MOVED if c not in NOT_EFFECTIVE),
           "identical_to_reference_after_cleaning_excluded": NOT_EFFECTIVE,
           "label_mismatches_mutants": [m["circuit_id"] for m in bad], "controls_not_preserved": [m["circuit_id"] for m in badc],
           "selection_rule": f"untranspiled unitary references with controls, <= {MAX_QUBITS} qubits, <= {MAX_CZ} CZ on a 6x9 grid"}
json.dump(summary, open(os.path.join(OUT, "selection_summary.json"), "w"), indent=1)
print(json.dumps(summary, indent=1))

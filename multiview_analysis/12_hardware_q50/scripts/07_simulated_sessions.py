"""Noiseless counterpart of the hardware experiment: the same circuits, shots, reference repeats and
decision rule, with counts sampled from the exact output distributions instead of the device.
Two simulated sessions are drawn, and 'detected in both' is used as on hardware.

python scripts/07_simulated_sessions.py
"""
import csv, json, math, os, sys
import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import Statevector
HERE = os.path.dirname(os.path.abspath(__file__)); PKG = os.path.dirname(HERE)
DATA = os.path.join(PKG, "data"); RES = os.path.join(PKG, "results")
SHOTS, REPS, ALPHA, BOOT = 4000, 8, 0.01, 2000
rng = np.random.default_rng(2026)
man = list(csv.DictReader(open(os.path.join(DATA, "manifest.csv"))))

def probs(row):
    qc = QuantumCircuit.from_qasm_file(os.path.join(DATA, row["qasm"])).remove_final_measurements(inplace=False)
    return Statevector(qc).probabilities()

def jsd(p, q):
    p = p / p.sum(); q = q / q.sum(); m = 0.5 * (p + q)
    kl = lambda x, y: float(np.sum(x[x > 0] * np.log2(x[x > 0] / y[x > 0])))
    return math.sqrt(max(0.0, 0.5 * kl(p, m) + 0.5 * kl(q, m)))

out = {}
refs = sorted({r["reference"] for r in man})
for rid in refs:
    grp = [r for r in man if r["reference"] == rid]
    pr = probs([r for r in grp if r["kind"] == "reference"][0])
    others = [(r["circuit_id"], probs(r)) for r in grp if r["kind"] != "reference"]
    for s in ("SIM1", "SIM2"):
        reps = [rng.multinomial(SHOTS, pr).astype(float) for _ in range(REPS)]
        pooled = sum(reps)
        loo = [jsd(v, pooled - v) for v in reps]
        ph = pooled / pooled.sum()
        boot = [jsd(rng.multinomial(SHOTS, ph).astype(float), rng.multinomial(int(pooled.sum()), ph).astype(float)) for _ in range(BOOT)]
        tau = max(float(np.quantile(boot, 1 - ALPHA)), max(loo))
        for cid, pc in others:
            c = rng.multinomial(SHOTS, pc).astype(float)
            out.setdefault(cid, {})[s] = int(jsd(c, pooled) > tau)
    print(rid, flush=True)
with open(os.path.join(RES, "simulated_sessions.csv"), "w", newline="") as f:
    w = csv.writer(f); w.writerow(["circuit_id", "sim_S1", "sim_S2", "sim_both"])
    for cid, d in sorted(out.items()):
        w.writerow([cid, d["SIM1"], d["SIM2"], int(d["SIM1"] and d["SIM2"])])

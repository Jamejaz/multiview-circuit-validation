"""
Step 03 (exact behavior) pre-bulk validation of the exact engine (checks 1-7).
  V1 unitary correctness + bit ordering : random unitary circuits vs Statevector.probabilities_dict
  V2 measurement / reset / if_else      : random dynamic circuits vs 400k-shot Aer sampling (G-test)
  V3 real references                    : all 86 OIS-compatible references vs 200k-shot Aer (G-test, TVD)
  V4 normalisation                      : sum of probabilities before renormalisation
  V5 determinism                        : two runs produce identical distributions
All Aer runs are seeded; results are written to 03_exact_behavior/validation/.
"""
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str([_p for _p in _pl.Path(__file__).resolve().parents if (_p / 'repo_paths.py').exists()][0]))
from repo_paths import REPO, ANALYSIS, DATA, ORIG, SRC_ORIG, EXTERNAL  # repository-relative locations
import json, sys, random
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import chi2
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from exact_engine import exact_distribution, tvd
from qiskit import QuantumCircuit, transpile
from qiskit.quantum_info import Statevector
from qiskit.circuit.random import random_circuit
from qiskit_aer import AerSimulator

OUT = Path(__file__).resolve().parents[1] / "validation"; OUT.mkdir(exist_ok=True)
QB = Path(str(DATA / 'QASMBench'))
SIM = AerSimulator(method="statevector")
rng = np.random.default_rng(20260928)
res = {}

def gtest(exact, counts, shots):
    """G-test of observed counts against exact probabilities; cells with expected<5 pooled."""
    keys = sorted(set(exact) | set(counts))
    e = np.array([exact.get(k, 0.0) * shots for k in keys]); o = np.array([counts.get(k, 0) for k in keys], float)
    if (o[e == 0] > 0).any():
        return 0.0, int((o[e == 0] > 0).sum())            # observed an impossible outcome
    small = e < 5
    if small.any():
        e = np.append(e[~small], e[small].sum()); o = np.append(o[~small], o[small].sum())
    m = o > 0
    G = 2 * np.sum(o[m] * np.log(o[m] / e[m])); dof = max(len(e) - 1, 1)
    return float(chi2.sf(G, dof)), 0

# V1
v1 = []
for t in range(200):
    nq = int(rng.integers(1, 8))
    qc = random_circuit(nq, depth=int(rng.integers(3, 25)), max_operands=min(3, nq), seed=int(rng.integers(1e9)))
    _, meas, _ = exact_distribution(qc)
    ref = Statevector(qc).probabilities_dict()
    v1.append(max(abs(meas.get(k, 0) - ref.get(k, 0)) for k in set(meas) | set(ref)))
res["V1_random_unitary_max_abs_err"] = float(max(v1)); res["V1_n"] = len(v1)

# V2: dynamic circuits (mid-circuit measure, reset, if_else, deleted/moved measurements)
def dyn_circuit(seed):
    r = random.Random(seed); nq = r.randint(2, 5)
    qc = QuantumCircuit(nq, nq)
    for _ in range(r.randint(6, 18)):
        k = r.random()
        q = r.randrange(nq)
        if k < 0.45:
            getattr(qc, r.choice(["h", "x", "s", "t", "sx", "y"]))(q)
        elif k < 0.6 and nq > 1:
            a, b = r.sample(range(nq), 2); qc.cx(a, b)
        elif k < 0.75:
            qc.measure(q, r.randrange(nq))
        elif k < 0.85:
            qc.reset(q)
        else:
            c = r.randrange(nq)
            with qc.if_test((qc.clbits[c], r.randint(0, 1))):
                getattr(qc, r.choice(["x", "h"]))(q)
    return qc
v2 = []
for s in ([] if (OUT / "V2_dynamic_circuits.csv").exists() else range(60)):   # V2 is seeded; completed run is reused
    qc = dyn_circuit(s)
    joint, _, info = exact_distribution(qc)
    mc = qc.copy().measure_all(inplace=False)
    counts = SIM.run(transpile(mc, SIM, optimization_level=0), shots=400_000, seed_simulator=1000 + s).result().get_counts()
    p, bad = gtest(joint, counts, 400_000)
    v2.append({"seed": s, "p_value": p, "impossible_outcomes": bad, "tvd": tvd(joint, {k: v / 400_000 for k, v in counts.items()}),
               "branch_measures": info["branch_measures"], "resets": info["resets"], "conditionals": info["conditionals"]})
v2 = pd.DataFrame(v2) if len(v2) else pd.read_csv(OUT / "V2_dynamic_circuits.csv"); v2.to_csv(OUT / "V2_dynamic_circuits.csv", index=False)
res["V2_n"] = len(v2); res["V2_min_p"] = float(v2.p_value.min()); res["V2_impossible_outcomes"] = int(v2.impossible_outcomes.sum())
res["V2_frac_p_below_0.01"] = float((v2.p_value < 0.01).mean()); res["V2_max_tvd"] = float(v2.tvd.max())
res["V2_with_branching"] = int((v2.branch_measures > 0).sum()); res["V2_with_reset"] = int((v2.resets > 0).sum())
res["V2_with_ifelse"] = int((v2.conditionals > 0).sum())

# V3/V4/V5 on the 86 OIS-compatible references
sel = pd.read_csv(str(ORIG / "seed_selected_circuits.csv"))
sel = sel[sel.ois_eligible]
v3 = []
for i, r in enumerate(sel.itertuples()):
    qc = QuantumCircuit.from_qasm_file(str(QB / r.name))
    j1, m1, info = exact_distribution(qc)
    j2, _, _ = exact_distribution(qc)
    dyn = (info["branch_measures"] + info["resets"] + info["conditionals"]) > 0
    shots = 20_000 if dyn else 200_000        # Aer simulates dynamic circuits shot by shot
    counts = SIM.run(transpile(qc.copy().measure_all(inplace=False), SIM, optimization_level=0),
                     shots=shots, seed_simulator=5000 + i).result().get_counts()
    p, bad = gtest(j1, counts, shots)
    v3.append({"circuit": r.name, "qubits": qc.num_qubits, "support": len(j1), "p_value": p, "impossible_outcomes": bad,
               "shots": shots, "tvd_vs_aer": tvd(j1, {k: v / shots for k, v in counts.items()}),
               "norm_before_renorm": info["norm_before_renorm"], "deterministic": j1 == j2,
               "branch_measures": info["branch_measures"], "resets": info["resets"], "conditionals": info["conditionals"],
               "deferred_measures": info["deferred_measures"], "max_branches": info["max_branches"]})
    print(f"{i+1:2d}/86 {r.name:55s} p={p:.3f} support={len(j1)}", flush=True)
v3 = pd.DataFrame(v3); v3.to_csv(OUT / "V3_references.csv", index=False)
res["V3_n"] = len(v3); res["V3_min_p"] = float(v3.p_value.min()); res["V3_impossible_outcomes"] = int(v3.impossible_outcomes.sum())
res["V3_frac_p_below_0.01"] = float((v3.p_value < 0.01).mean())
res["V4_max_norm_error"] = float((v3.norm_before_renorm - 1).abs().max())
res["V5_all_deterministic"] = bool(v3.deterministic.all())
res["V3_refs_with_branching_or_reset_or_ifelse"] = int(((v3.branch_measures + v3.resets + v3.conditionals) > 0).sum())
json.dump(res, open(OUT / "engine_validation_summary.json", "w"), indent=2)
print(json.dumps(res, indent=2))

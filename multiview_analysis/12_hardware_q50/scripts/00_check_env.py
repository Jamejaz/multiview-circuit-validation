"""Step 0: check the software, the server URL and the Q50 backend; optionally run one Bell test.

python scripts/00_check_env.py            # no QPU time
python scripts/00_check_env.py --bell     # one 2-qubit circuit, 1,000 shots
"""
import argparse, json, os, platform, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import q50_common as C

ap = argparse.ArgumentParser()
ap.add_argument("--url"); ap.add_argument("--device", default="q50")
ap.add_argument("--bell", action="store_true")
a = ap.parse_args()
LOG = os.path.join(C.RESULTS, "env_check.jsonl")

info = {"python": platform.python_version()}
for mod in ("qiskit", "iqm.qiskit_iqm", "iqm.iqm_client", "numpy"):
    try:
        m = __import__(mod, fromlist=["x"]); info[mod] = getattr(m, "__version__", "?")
    except Exception as e:
        info[mod] = "MISSING " + repr(e)
info["env_vars"] = {k: (v if "TOKEN" not in k.upper() else "***") for k, v in os.environ.items()
                    if any(s in k.upper() for s in ("CORTEX", "IQM", "DEVICE", "QUANTUM", "RUN_SETUP"))}
C.log(LOG, {"step": "versions", **info})

backend, url, src = C.get_backend(a.url, a.device)
t = backend.target
edges = sorted({tuple(q) for name in t.operation_names for q in (t.qargs_for_operation_name(name) or []) if len(q) == 2})
C.log(LOG, {"step": "backend", "name": getattr(backend, "name", "?"), "url_from": src,
            "num_qubits": t.num_qubits, "operations": sorted(t.operation_names),
            "two_qubit_pairs": len(edges),
            "has_error_rates": any((t[op][q].error is not None) for op in t.operation_names
                                   for q in (t.qargs_for_operation_name(op) or []) if t[op][q] is not None)})

if a.bell:
    from qiskit import QuantumCircuit, transpile
    qc = QuantumCircuit(2); qc.h(0); qc.cx(0, 1); qc.measure_all()
    tc = transpile(qc, backend=backend, optimization_level=1, seed_transpiler=1)
    job = backend.run(tc, shots=1000)
    C.log(LOG, {"step": "bell_submitted", "job_id": job.job_id()})
    res = job.result()
    C.log(LOG, {"step": "bell_result", "counts": res.get_counts(), "meta": C.result_metadata(job, res)})
print("\nOK. Check results/env_check.jsonl, especially 'calibration_fields' after --bell.")

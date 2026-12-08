"""Revision check: input-independent equivalence labels with MQT QCEC.

Label question: does the mutant produce the same distribution over the study's observable (all classical registers
plus a final measurement of every qubit) as its reference, for EVERY computational-basis input, not only |0...0>?

Both circuits are made unitary by the deferred-measurement principle, with one common layout:
  data qubits 0..n-1 | one record ancilla per classical bit | garbage ancillas (padded to the same count in both)
  measure q -> c : if record(c) already holds a write, SWAP it into a fresh garbage ancilla; then CX(q, record(c))
  reset q        : SWAP(q, fresh garbage ancilla)
  barrier        : dropped
All ancillas start in |0> (ancillary); garbage ancillas are not observed (garbage). Data and record qubits are the
observed outputs, so QCEC's partial-equivalence check (equal outcome probabilities on the observed qubits for every
input of the data qubits) is exactly the input-independent version of the study's observable.
Pairs whose measurements are all terminal (each classical bit written once, identical measurement map, no reset or
classical control) are checked directly with QCEC's standard flow, which handles final measurements itself.
Circuits with classically controlled operations are not transformed and are reported as 'unsupported_classical_control'.
Every pair gets a hard deadline; a timeout is recorded, never dropped.
Usage: run_qcec.py [--deadline 30] [--workers 1]
"""
import sys, argparse, time, json
from pathlib import Path
HERE = Path(__file__).resolve()
REPO = [p for p in HERE.parents if (p / "repo_paths.py").exists()][0]
sys.path.insert(0, str(REPO))
from repo_paths import ANALYSIS, DATA
import pandas as pd
import mqt.qcec  # noqa: F401  imported once here so that every forked worker inherits it
from mqt.core.plugins.qiskit import qiskit_to_mqt  # noqa: F401
from qiskit import QuantumCircuit  # noqa: F401
A = Path(ANALYSIS); QB = Path(DATA) / "QASMBench"; OUT = HERE.parents[1]; (OUT / "parts").mkdir(exist_ok=True)

class Unsupported(Exception):
    pass

def deferred(qc, n_garbage_target=None):
    """Return (circuit, n_data, n_record, n_garbage_used)."""
    from qiskit import QuantumCircuit
    n, ncl = qc.num_qubits, qc.num_clbits
    ops = []
    for ins in qc.data:
        nm = ins.operation.name
        if nm in ("if_else", "while_loop", "for_loop", "switch_case") or getattr(ins.operation, "condition", None):
            raise Unsupported("classical_control")
        ops.append((nm, ins))
    g_needed = 0; written = set()
    for nm, ins in ops:
        if nm == "measure":
            c = qc.find_bit(ins.clbits[0]).index
            if c in written: g_needed += 1
            written.add(c)
        elif nm == "reset":
            g_needed += 1
    ng = g_needed if n_garbage_target is None else n_garbage_target
    out = QuantumCircuit(n + ncl + ng)
    rec = lambda c: n + c
    nxt = [n + ncl]; written = set()
    def fresh():
        i = nxt[0]; nxt[0] += 1; return i
    for nm, ins in ops:
        qs = [qc.find_bit(q).index for q in ins.qubits]
        if nm == "barrier":
            continue
        if nm == "measure":
            c = qc.find_bit(ins.clbits[0]).index
            if c in written:
                out.swap(rec(c), fresh())
            written.add(c); out.cx(qs[0], rec(c))
        elif nm == "reset":
            out.swap(qs[0], fresh())
        elif nm == "delay":
            continue
        else:
            if ins.clbits:
                raise Unsupported(f"op_with_clbits:{nm}")
            out.append(ins.operation, qs)
    return out, n, ncl, g_needed

def to_mqt(circ, n_obs):
    from mqt.core.plugins.qiskit import qiskit_to_mqt
    q = qiskit_to_mqt(circ)
    for i in range(n_obs, circ.num_qubits):
        q.set_circuit_qubit_ancillary(i); q.set_circuit_qubit_garbage(i)
    return q

def terminal_map(qc):
    """(True, measurement map) when every measurement is terminal (no later operation on that qubit), each classical bit is
    written once, and there is no reset or classical control; otherwise (False, None)."""
    seen, mp, bits = set(), [], set()
    for ins in qc.data:
        nm = ins.operation.name; qs = {qc.find_bit(q).index for q in ins.qubits}
        if nm in ("reset", "if_else", "while_loop", "for_loop", "switch_case") or getattr(ins.operation, "condition", None):
            return False, None
        if nm == "barrier":
            continue
        if nm == "measure":
            c = qc.find_bit(ins.clbits[0]).index
            if c in bits: return False, None
            bits.add(c); seen |= qs; mp.append((min(qs), c)); continue
        if qs & seen:
            return False, None
    return True, tuple(sorted(mp))

def strip_barriers(qc):
    """Barriers removed, and every qubit that the circuit does not measure is measured at the end into an extra
    register. The study's observable includes the final measurement of every qubit (measure_all); without this step
    QCEC treats unmeasured qubits as garbage and ignores them."""
    from qiskit import ClassicalRegister
    out = qc.copy_empty_like()
    measured = set()
    for ins in qc.data:
        if ins.operation.name == "barrier": continue
        if ins.operation.name == "measure": measured.add(qc.find_bit(ins.qubits[0]).index)
        out.append(ins)
    rest = [i for i in range(qc.num_qubits) if i not in measured]
    if rest:
        cr = ClassicalRegister(len(rest), "obs_rest"); out.add_register(cr)
        for k, i in enumerate(rest): out.measure(i, cr[k])
    return out

def label(ref, mut, deadline):
    import mqt.qcec as qcec
    t1, m1 = terminal_map(ref); t2, m2 = terminal_map(mut)
    if t1 and t2 and m1 == m2:
        # Static pair with identical terminal measurements: the observable is a function of the final basis outcome,
        # so QCEC's standard check on the circuits (final measurements handled by QCEC) decides it directly.
        t = time.perf_counter()
        try:
            res = qcec.verify(strip_barriers(ref), strip_barriers(mut), timeout=float(deadline), run_zx_checker=False,
                              remove_diagonal_gates_before_measure=True)
            return {"status": "ok", "method": "terminal", "equivalence": str(res.equivalence), "seconds": time.perf_counter() - t,
                    "qubits_total": ref.num_qubits, "garbage": 0}
        except Exception as e:
            return {"status": "error", "method": "terminal", "detail": repr(e)[:200], "seconds": time.perf_counter() - t}
    try:
        _, n1, c1, g1 = deferred(ref); _, n2, c2, g2 = deferred(mut)
    except Unsupported as e:
        return {"status": "unsupported", "detail": str(e)}
    if (n1, c1) != (n2, c2):
        return {"status": "unsupported", "detail": "different_register_sizes"}
    G = max(g1, g2)
    r, _, _, _ = deferred(ref, G); m, _, _, _ = deferred(mut, G)
    nobs = n1 + c1
    t = time.perf_counter()
    try:
        # the hard-timeout worker accepts Qiskit circuits only, so ancilla/garbage flags travel through OpenQASM is
        # not possible; run in-process with the cooperative timeout and guard with a process-level deadline.
        res = qcec.verify(to_mqt(r, nobs), to_mqt(m, nobs), timeout=float(deadline), check_partial_equivalence=True,
                          run_zx_checker=False)
        return {"status": "ok", "method": "deferred", "equivalence": str(res.equivalence), "seconds": time.perf_counter() - t,
                "qubits_total": r.num_qubits, "garbage": G}
    except Exception as e:
        return {"status": "error", "detail": repr(e)[:200], "seconds": time.perf_counter() - t}

def work(args):
    mid, rpath, mpath, deadline = args
    from qiskit import QuantumCircuit
    from multiprocessing import Process, Queue
    q = Queue()
    def run():
        ref = QuantumCircuit.from_qasm_file(rpath); mut = QuantumCircuit.from_qasm_file(mpath)
        q.put(label(ref, mut, deadline))
    p = Process(target=run); t = time.time(); p.start(); p.join(deadline + 5)
    if p.is_alive():
        p.kill(); p.join(); out = {"status": "timeout", "seconds": time.time() - t}
    else:
        out = q.get() if not q.empty() else {"status": "error", "detail": f"exitcode {p.exitcode}"}
    out["mutant_id"] = mid
    return out

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--deadline", type=float, default=30); ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--limit", type=int, default=0); a = ap.parse_args()
    g = pd.read_csv(A / "02_populations/population_generated.tsv", sep="\t"); g = g[g.mutation_status == "EFFECTIVE"]
    if a.limit: g = g.sample(a.limit, random_state=0)
    done = set()
    res_f = OUT / "qcec_labels.jsonl"
    if res_f.exists():
        done = {json.loads(l)["mutant_id"] for l in open(res_f)}
    jobs = [(r.mutant_id, str(QB / r.reference_path), str(A / "01_mutant_regeneration/regenerated/qasm" / r.mutant_file), a.deadline)
            for r in g.itertuples() if r.mutant_id not in done]
    from multiprocessing.pool import ThreadPool
    t0 = time.time()
    with open(res_f, "a") as f, ThreadPool(a.workers) as pool:
        for i, out in enumerate(pool.imap_unordered(work, jobs)):
            f.write(json.dumps(out) + "\n"); f.flush()
            if i % 50 == 0: print(f"{time.time()-t0:7.0f}s {i+1}/{len(jobs)} {out.get('status')} {out.get('equivalence','')}", flush=True)

if __name__ == "__main__":
    main()

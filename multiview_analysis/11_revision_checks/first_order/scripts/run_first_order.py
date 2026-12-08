"""Revision check: a first-order corpus, exactly one change per mutant.

The eight operators of the study (study_code/mutation_pipeline.inject_severity) applied ONCE:
  gate_deletion_1q / gate_deletion_2q : delete one instruction acting on one / two qubits (same eligibility as the study)
  gate_insertion                      : insert one H, X or S at one position on one qubit
  gate_substitution                   : replace one eligible single-qubit gate (same substitution map)
  gate_reorder                        : exchange one pair of instructions
  trojan_NOT / trojan_H               : insert one X / H at one position on one qubit
  qubit_swap                          : append one SWAP of two qubits
K = 5 distinct locations per operator and reference (fewer when fewer exist), for the 86 OIS-compatible references
(at most 14 qubits). Seed: random.Random(f"{reference}|{operator}|20261027").
Each mutant: exact output distribution (the study's observable), effective = instruction list changed,
behavior-changing = OIS_ideal < 0.95, and the six original pre-execution scores, computed exactly as the stored
mutant scores (paper_bridge.score_pair_timed with the corpus-order cache; verified to reproduce stored values).
Usage: run_first_order.py [--workers 2] [--k 5]
"""
import sys, argparse, time, random
from pathlib import Path
HERE = Path(__file__).resolve()
REPO = [p for p in HERE.parents if (p / "repo_paths.py").exists()][0]
sys.path.insert(0, str(REPO)); sys.path.insert(0, str(REPO / "multiview_analysis/10_compiler_controls/scripts"))
from repo_paths import ANALYSIS, DATA
import pandas as pd
A = Path(ANALYSIS); OUT = HERE.parents[1]; (OUT / "parts").mkdir(exist_ok=True); (OUT / "qasm").mkdir(exist_ok=True)
OPS = ["gate_deletion_1q", "gate_deletion_2q", "gate_insertion", "gate_substitution", "gate_reorder", "trojan_NOT", "trojan_H", "qubit_swap"]
METRICS = ("SIS", "CISS", "GSS", "EJS", "GES", "GED")
SUB = {"h": "x", "x": "h", "s": "t", "t": "s", "z": "x", "y": "h", "sx": "h", "rx": "h", "ry": "x", "rz": "s"}

def candidates(qc, op, rng, k):
    from qiskit.circuit import CircuitInstruction
    from qiskit.circuit.library import HGate, XGate, SGate, TGate
    G = {"h": HGate, "x": XGate, "s": SGate, "t": TGate}
    n, L = qc.num_qubits, len(qc.data)
    out = []
    def pick(pop):
        pop = list(pop); return rng.sample(pop, min(k, len(pop)))
    if op in ("gate_deletion_1q", "gate_deletion_2q"):
        w = 1 if op.endswith("1q") else 2
        for i in pick(i for i, s in enumerate(qc.data) if s.operation.num_qubits == w):
            q = qc.copy(); q.data = [s for j, s in enumerate(q.data) if j != i]; out.append((f"del{i}", q))
    elif op == "gate_substitution":
        for i in pick(i for i, s in enumerate(qc.data) if s.operation.num_qubits == 1 and s.operation.name.lower() in SUB):
            q = qc.copy(); q.data[i] = CircuitInstruction(G[SUB[q.data[i].operation.name.lower()]](), qubits=q.data[i].qubits)
            out.append((f"sub{i}", q))
    elif op in ("gate_insertion", "trojan_NOT", "trojan_H"):
        names = ["h", "x", "s"] if op == "gate_insertion" else (["x"] if op == "trojan_NOT" else ["h"])
        space = [(p, b, g) for p in range(L + 1) for b in range(n) for g in names]
        for p, b, g in pick(space):
            q = qc.copy(); q.data.insert(p, CircuitInstruction(G[g](), qubits=[q.qubits[b]])); out.append((f"ins{p}_{b}_{g}", q))
    elif op == "gate_reorder":
        pairs = set()
        while len(pairs) < min(k, L * (L - 1) // 2) and L >= 2:
            i, j = sorted(rng.sample(range(L), 2)); pairs.add((i, j))
        for i, j in sorted(pairs):
            q = qc.copy(); d = list(q.data); d[i], d[j] = d[j], d[i]; q.data = d; out.append((f"swp{i}_{j}", q))
    elif op == "qubit_swap" and n >= 2:
        for a, b in pick((a, b) for a in range(n) for b in range(a + 1, n)):
            q = qc.copy(); q.swap(a, b); out.append((f"qsw{a}_{b}", q))
    return out

def sig(qc):
    return [(s.operation.name, tuple(str(p) for p in s.operation.params), tuple(qc.find_bit(x).index for x in s.qubits),
             tuple(qc.find_bit(x).index for x in s.clbits)) for s in qc.data]

def work(job):
    ref_id, path, k = job
    part = OUT / "parts" / f"{ref_id}.csv"
    if part.exists(): return ref_id, "cached"
    import paper_bridge as B
    from qiskit import QuantumCircuit, qasm2
    ref = QuantumCircuit.from_qasm_file(path); p_ref, _, _ = B.exact_joint(ref); ctx = B.ref_context(ref); rs = sig(ref)
    rows = []
    for op in OPS:
        rng = random.Random(f"{ref_id}|{op}|20261027")
        for loc, m in candidates(ref, op, rng, k):
            mid = f"{ref_id}__{op}__{loc}"
            r = {"mutant_id": mid, "reference_id": ref_id, "operator": op, "location": loc, "effective": sig(m) != rs}
            try:
                pm, _, _ = B.exact_joint(m); r["B_ideal"] = B.b_ideal(p_ref, pm); r["tv_exact"] = B.tvd(p_ref, pm)
                s, _ = B.score_pair_timed(ref, m, ctx)
                for kk in METRICS: r[f"score_{kk}"] = s[kk]
                (OUT / "qasm" / f"{mid}.qasm").write_text(qasm2.dumps(m)); r["status"] = "ok"
            except Exception as e:
                r["status"] = "error"; r["error"] = repr(e)[:200]
            rows.append(r)
    pd.DataFrame(rows).to_csv(part, index=False)
    return ref_id, f"{len(rows)} mutants"

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--workers", type=int, default=2); ap.add_argument("--k", type=int, default=5); a = ap.parse_args()
    x = pd.read_csv(A / "04_cross_view/cross_view_P3.csv"); g = pd.read_csv(A / "02_populations/population_generated.tsv", sep="\t")
    rp = g.drop_duplicates("reference_id").set_index("reference_id").reference_path
    jobs = [(r.replace(".qasm", ""), str(Path(DATA) / "QASMBench" / rp[r]), a.k) for r in sorted(x.reference_id.unique())]
    jobs.sort(key=lambda j: -Path(j[1]).stat().st_size)
    from multiprocessing import Pool
    t0 = time.time()
    with Pool(a.workers) as pool:
        for rid, msg in pool.imap_unordered(work, jobs):
            print(f"{time.time()-t0:7.0f}s {rid} {msg}", flush=True)
    df = pd.concat([pd.read_csv(p) for p in sorted((OUT / "parts").glob("*.csv"))]); df.to_csv(OUT / "first_order_mutants.csv", index=False)
    print(len(df), df.status.value_counts().to_dict())

if __name__ == "__main__":
    main()

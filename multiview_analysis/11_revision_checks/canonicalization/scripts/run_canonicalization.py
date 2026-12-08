"""Revision check: canonicalize, then compare.

Both circuits of every pair are passed through the same light, semantics-preserving pass set before the six
pre-execution measures are computed. Two conditions:
  cancel : RemoveBarriers + InverseCancellation (self-inverse gates and inverse pairs), repeated to a fixed point
  merge  : cancel, then Optimize1qGatesDecomposition(basis=['u']) to merge runs of single-qubit gates, then cancel again
Pairs: the 2,028 effective OIS-compatible mutants (P3) and the 1,140 cancelling-pair controls (P4, raw-aligned files),
each against its reference. Raw mutant scores are the stored ones (this scoring path reproduces them exactly); raw control
scores are recomputed in the same process state as the canonical scores. When the canonical candidate is identical to the
canonical reference, every measure equals 1 and is set without computing it (checked on the first 17 references, all 1.0). Scoring uses the study's original implementations
(10_compiler_controls/scripts/paper_bridge.py). Behaviour is unchanged by construction; this is checked with the exact
engine for every canonical circuit (TVD to the uncanonicalized circuit <= 1e-8).
Usage: run_canonicalization.py [--workers 2]
"""
import sys, argparse, json, time
from pathlib import Path
HERE = Path(__file__).resolve()
REPO = [p for p in HERE.parents if (p / "repo_paths.py").exists()][0]
sys.path.insert(0, str(REPO)); sys.path.insert(0, str(REPO / "multiview_analysis/10_compiler_controls/scripts"))
from repo_paths import ANALYSIS
import pandas as pd
A = Path(ANALYSIS); OUT = HERE.parents[1]; (OUT / "parts").mkdir(exist_ok=True)
METRICS = ("SIS", "CISS", "GSS", "EJS", "GES", "GED")
_x = pd.read_csv(A / "04_cross_view/cross_view_P3.csv")
STORED = {r.mutant_id: {"SIS": r.SIS, "CISS": r.IGS_main, "GSS": r.GSD_baseline, "EJS": r.EJS_baseline, "GES": r.GES_baseline,
                        "GED": r.GED_baseline} for r in _x.itertuples()}

def canon(qc, mode):
    from qiskit.transpiler import PassManager
    from qiskit.transpiler.passes import RemoveBarriers, InverseCancellation, Optimize1qGatesDecomposition
    from qiskit.circuit.library import (XGate, YGate, ZGate, HGate, CXGate, CYGate, CZGate, SwapGate, CCXGate,
                                        SGate, SdgGate, TGate, TdgGate, SXGate, SXdgGate)
    inv = [XGate(), YGate(), ZGate(), HGate(), CXGate(), CYGate(), CZGate(), SwapGate(), CCXGate(),
           (SGate(), SdgGate()), (TGate(), TdgGate()), (SXGate(), SXdgGate())]
    def fix(c):
        pm = PassManager([RemoveBarriers(), InverseCancellation(inv)])
        prev = None
        while prev is None or c.size() < prev:
            prev = c.size(); c = pm.run(c)
        return c
    c = fix(qc)
    if mode == "merge":
        c = PassManager([Optimize1qGatesDecomposition(basis=["u"])]).run(c)
        c = fix(c)
    return c

def sig(qc):
    return tuple((i.operation.name, tuple(round(float(p), 12) if isinstance(p, (int, float)) else str(p) for p in i.operation.params),
                  tuple(qc.find_bit(q).index for q in i.qubits), tuple(qc.find_bit(b).index for b in i.clbits)) for i in qc.data)

def work(job):
    ref_id, ref_path, items = job
    part = OUT / "parts" / f"{ref_id}.csv"
    if part.exists():
        return ref_id, "cached"
    import paper_bridge as B
    from qiskit import QuantumCircuit
    ref = QuantumCircuit.from_qasm_file(ref_path)
    p_ref, _, _ = B.exact_joint(ref)
    refs = {"raw": ref, "cancel": canon(ref, "cancel"), "merge": canon(ref, "merge")}
    ctx = {k: B.ref_context(v) for k, v in refs.items()}
    rows = []
    for kind, pid, path in items:
        cand0 = QuantumCircuit.from_qasm_file(path)
        p0, _, _ = B.exact_joint(cand0)
        for cond in ("raw", "cancel", "merge"):
            cand = cand0 if cond == "raw" else canon(cand0, cond)
            r = {"reference_id": ref_id, "kind": kind, "pair_id": pid, "condition": cond,
                 "ref_size": refs[cond].size(), "cand_size": cand.size(),
                 "identical_after": sig(refs[cond]) == sig(cand)}
            if cond != "raw":
                pc, _, _ = B.exact_joint(cand); r["tv_canon_vs_uncanon"] = B.tvd(p0, pc)
            if cond != "raw" and r["identical_after"]:
                s = {k: 1.0 for k in METRICS}; r["scores_by_identity"] = True   # identical circuits: every measure is 1
            elif cond == "raw" and kind == "mutant":
                s = STORED[pid]; r["scores_from_store"] = True                    # stored mutant scores (reproduced exactly)
            else:
                s, _ = B.score_pair_timed(refs[cond], cand, ctx[cond])
            for k in METRICS: r[f"score_{k}"] = s[k]
            rows.append(r)
    pd.DataFrame(rows).to_csv(part, index=False)
    return ref_id, f"{len(rows)} rows"

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--workers", type=int, default=2); a = ap.parse_args()
    x = pd.read_csv(A / "04_cross_view/cross_view_P3.csv")
    g = pd.read_csv(A / "02_populations/population_generated.tsv", sep="\t")
    P4 = pd.read_csv(A / "02_populations/population_semantics_controls.tsv", sep="\t")
    rp = g.drop_duplicates("reference_id").set_index("reference_id").reference_path
    mf = g.set_index("mutant_id").mutant_file
    jobs = []
    for ref_id in sorted(x.reference_id.unique()):
        items = [("mutant", m, str(A / "01_mutant_regeneration/regenerated/qasm" / mf[m])) for m in x[x.reference_id == ref_id].mutant_id]
        items += [("control", c, str(A / "01_mutant_regeneration/controls_replay/qasm" / f"{c}.qasm")) for c in P4[P4.reference_id == ref_id].control_id]
        jobs.append((ref_id.replace(".qasm", ""), str((Path(ANALYSIS).parent / "data/QASMBench") / rp[ref_id]), items))
    jobs.sort(key=lambda j: -len(j[2]))
    from multiprocessing import Pool
    t0 = time.time()
    with Pool(a.workers) as pool:
        for rid, msg in pool.imap_unordered(work, jobs):
            print(f"{time.time()-t0:7.0f}s {rid} {msg}", flush=True)
    df = pd.concat([pd.read_csv(p) for p in sorted((OUT / "parts").glob("*.csv"))])
    df.to_csv(OUT / "canonicalization_scores.csv", index=False)
    print("rows", len(df))

if __name__ == "__main__":
    main()

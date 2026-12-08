"""Revision check: does canonicalization also remove the COMPILER-derived controls?

Same pass set as ../canonicalization ('merge': barrier removal, inverse cancellation to a fixed point, single-qubit
gate merging, inverse cancellation again), applied to BOTH circuits of every pair.
Pairs: all 608 cross-stage controls C vs T_s(C) and all 304 stage-aligned controls T_0(C) vs T_17(C), plus a random
sample (numpy default_rng(20261027)) of 1,000 behavior-changing compiled mutants per comparison
(cross-stage C vs T_s(M(C)); stage-aligned T_s(C) vs T_s(M(C))). Compilation uses the step-10 function and seeds unchanged.
Raw scores of the same pairs are taken from 10_compiler_controls/full/cases.csv.
"""
import sys, time
from pathlib import Path
HERE = Path(__file__).resolve(); REPO = [p for p in HERE.parents if (p / "repo_paths.py").exists()][0]
sys.path.insert(0, str(REPO)); sys.path.insert(0, str(REPO / "multiview_analysis/10_compiler_controls/scripts"))
sys.path.insert(0, str(REPO / "multiview_analysis/11_revision_checks/canonicalization/scripts"))
from repo_paths import ANALYSIS
import numpy as np, pandas as pd
A = Path(ANALYSIS); OUT = HERE.parents[1]; (OUT / "parts").mkdir(exist_ok=True)
METRICS = ("SIS", "CISS", "GSS", "EJS", "GES", "GED")

def work(job):
    cid, ref_path, cases = job
    part = OUT / "parts" / f"{cid}.csv"
    if part.exists(): return cid, "cached"
    import paper_bridge as B
    from run_compiler_controls import compile_circuit
    from run_canonicalization import canon, sig
    from qiskit import QuantumCircuit
    C = QuantumCircuit.from_qasm_file(ref_path); Cc = canon(C, "merge")
    comp, ctxs, rows = {}, {}, []
    def T(tf, sd):
        if (tf, sd) not in comp: comp[(tf, sd)] = canon(compile_circuit(C, tf, int(sd)), "merge")
        return comp[(tf, sd)]
    def ctx(key, circ):
        if key not in ctxs: ctxs[key] = B.ref_context(circ)
        return ctxs[key]
    muts = {}
    for c in cases:
        try:
            if c["case_type"] == "compiler_benign_cross_stage":
                L, R, key = Cc, T(c["transform"], c["compiler_seed"]), "C"
            elif c["case_type"] == "compiler_benign_stage_aligned":
                s0, s1 = str(c["compiler_seed"]).split(":"); L, R, key = T(c["transform"], s0), T(c["transform"], s1), ("T", c["transform"], s0)
            else:
                if c["source_id"] not in muts: muts[c["source_id"]] = QuantumCircuit.from_qasm_file(c["mutant_path"])
                Rm = canon(compile_circuit(muts[c["source_id"]], c["transform"], int(c["compiler_seed"])), "merge")
                if c["case_type"] == "compiled_mutant_cross_stage": L, R, key = Cc, Rm, "C"
                else: L, R, key = T(c["transform"], c["compiler_seed"]), Rm, ("T", c["transform"], str(c["compiler_seed"]))
            r = {k: c[k] for k in ("case_id", "case_type", "transform", "compiler_seed", "source_id")}
            r["identical_after"] = sig(L) == sig(R)
            s = {k: 1.0 for k in METRICS} if r["identical_after"] else B.score_pair_timed(L, R, ctx(key, L))[0]
            for k in METRICS: r[f"canon_{k}"] = s[k]
            r["status"] = "ok"
        except Exception as e:
            r = {"case_id": c["case_id"], "status": "error", "error": repr(e)[:200]}
        rows.append(r)
    pd.DataFrame(rows).to_csv(part, index=False)
    return cid, f"{len(rows)} cases"

def main():
    d = pd.read_csv(A / "10_compiler_controls/full/cases.csv", low_memory=False).reset_index().rename(columns={"index": "case_id"})
    refs = pd.read_csv(A / "10_compiler_controls/manifests/references_full.csv")
    muts = pd.read_csv(A / "10_compiler_controls/manifests/mutants_full.csv")
    mp = dict(zip(muts.mutant_id, [str((A / "10_compiler_controls/manifests" / p).resolve()) for p in muts.qasm_path]))
    rng = np.random.default_rng(20261027)
    sel = [d[d.case_type.isin(["compiler_benign_cross_stage", "compiler_benign_stage_aligned"])]]
    for ct in ["compiled_mutant_cross_stage", "compiled_mutant_stage_aligned"]:
        p = d[(d.case_type == ct) & d.behavior_change_0_95]
        sel.append(p.iloc[rng.choice(len(p), 1000, replace=False)])
    S = pd.concat(sel); S["mutant_path"] = S.source_id.map(mp)
    S[["case_id"]].to_csv(OUT / "selected_case_ids.csv", index=False)
    rp = dict(zip(refs.circuit_id, [str((A / "10_compiler_controls/manifests" / p).resolve()) for p in refs.qasm_path]))
    jobs = [(cid, rp[cid], g.to_dict("records")) for cid, g in S.groupby("circuit_id")]
    jobs.sort(key=lambda j: -len(j[2]))
    from multiprocessing import Pool
    t0 = time.time()
    with Pool(2) as pool:
        for cid, msg in pool.imap_unordered(work, jobs): print(f"{time.time()-t0:7.0f}s {cid} {msg}", flush=True)
    out = pd.concat([pd.read_csv(p) for p in sorted((OUT / "parts").glob("*.csv"))])
    out = out.merge(d[["case_id", "B_ideal", "behavior_change_0_95", "representation_changed"] + [f"score_{m}" for m in METRICS]], on="case_id", how="left")
    out.to_csv(OUT / "canon_compiler_cases.csv", index=False); print(len(out), out.status.value_counts().to_dict())

if __name__ == "__main__":
    main()

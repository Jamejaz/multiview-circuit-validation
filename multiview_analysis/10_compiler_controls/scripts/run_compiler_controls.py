#!/usr/bin/env python3
"""Compiler-derived controls and compiled mutants (adapted from protocol/pilot_compiler_extension.py).

Changes to the pilot runner, as required by the protocol (source-specific manifest and metric bridge):
  * Scores: the six ORIGINAL implementations through paper_bridge (no re-implementation), with the
    unitary-fingerprint cache in the state the study's code has when it scores a pair (see paper_bridge).
  * Behaviour: the study's exact engine and observable (joint over all classical registers of
    circuit + measure_all). For compiled circuits the final readout of logical qubit i is taken from the
    physical qubit holding i at the end (final_index_layout); the mapping is recorded per case.
    The pilot runner's own terminal-measurement oracle is not used; mid-circuit measurements are handled by the
    study's engine instead of being excluded.
  * Per-metric scoring time, compile time, exact-engine time, 2q-gate count and depth before/after, op names.
  * One CSV per reference (resumable); errors and exclusions are kept, never dropped.
Transform configurations and seeds are those of protocol/protocol.json, unchanged.

Case types (protocol names):
  compiler_benign_cross_stage   C vs T_s(C)
  compiled_mutant_cross_stage   C vs T_s(M(C))
  compiler_benign_stage_aligned T_0(C) vs T_17(C)
  compiled_mutant_stage_aligned T_s(C) vs T_s(M(C))
"""
from __future__ import annotations
import argparse, csv, hashlib, json, os, platform, sys, time, traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
CONFIGS = ("optimize_1", "optimize_3", "basis_translate", "line_route_1")
TV_TOL = 1e-8
METRICS = ("SIS", "CISS", "GSS", "EJS", "GES", "GED")


def cli():
    p = argparse.ArgumentParser()
    p.add_argument("--references", required=True, type=Path)
    p.add_argument("--mutants", type=Path)
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--configs", nargs="+", choices=CONFIGS, default=list(CONFIGS))
    p.add_argument("--seeds", nargs="+", type=int, default=[0, 17])
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--only", nargs="*", default=None, help="circuit_ids to run (default: all in manifest)")
    return p.parse_args()


def load_manifest(path):
    with open(path, encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        r["_path"] = str((path.parent / r["qasm_path"]).resolve())
        if not Path(r["_path"]).is_file():
            raise FileNotFoundError(r["_path"])
    return rows


def compile_circuit(qc, name, seed):
    """Identical to compile_circuit of the pilot runner."""
    from qiskit import transpile
    from qiskit.transpiler import CouplingMap
    kw = {"seed_transpiler": seed}
    if name == "optimize_1":
        kw["optimization_level"] = 1
    elif name == "optimize_3":
        kw["optimization_level"] = 3
    elif name == "basis_translate":
        kw.update(optimization_level=0, basis_gates=["rz", "sx", "x", "cx"])
    elif name == "line_route_1":
        if qc.num_qubits < 2:
            raise ValueError("line_route_1 requires at least two qubits")
        edges = [(i, i + 1) for i in range(qc.num_qubits - 1)]
        edges += [(j, i) for i, j in edges]
        kw.update(optimization_level=1, basis_gates=["rz", "sx", "x", "cx"], coupling_map=CouplingMap(edges),
                  layout_method="sabre", routing_method="sabre")
    else:
        raise ValueError(name)
    return transpile(qc, **kw)


def signature(qc):
    """The pilot runner's instruction_signature (op name, qubit indices, clbit indices, params)."""
    return tuple((i.operation.name, tuple(qc.find_bit(q).index for q in i.qubits),
                  tuple(qc.find_bit(c).index for c in i.clbits), tuple(str(p) for p in i.operation.params))
                 for i in qc.data)


def sig_hash(qc):
    return hashlib.sha256(repr(signature(qc)).encode()).hexdigest()[:16]


def stats(qc):
    ops = qc.count_ops()
    return {"n_ops": len(qc.data), "depth": qc.depth(), "n_2q": sum(1 for i in qc.data if len(i.qubits) == 2),
            "op_names": "|".join(sorted(ops))}


def nonterminal_measure(qc):
    seen = set()
    for i in qc.data:
        n = i.operation.name
        qs = {qc.find_bit(q).index for q in i.qubits}
        if n == "measure":
            seen |= qs
        elif n != "barrier" and qs & seen:
            return True
        if n in ("reset", "if_else", "while_loop", "for_loop", "switch_case"):
            return True
    return False


def run_reference(args_tuple):
    ref, muts, configs, seeds, outdir = args_tuple
    import paper_bridge as B
    from qiskit import QuantumCircuit
    cid = ref["circuit_id"]
    part = outdir / "parts" / f"{cid}.csv"; errf = outdir / "parts" / f"{cid}.errors.json"
    if part.exists() and errf.exists():
        return cid, "cached"
    rows, errors = [], []
    t_ref0 = time.time()
    qc = QuantumCircuit.from_qasm_file(ref["_path"])
    n = qc.num_qubits
    p_ref, _, _ = B.exact_joint(qc)
    ctx_ref = B.ref_context(qc)
    base = {"circuit_id": cid, "algorithm_id": ref["algorithm_id"], "family": ref["family"], "qubits": n}
    st_ref = stats(qc)
    mut_c = []
    for m in muts:
        try:
            mc = QuantumCircuit.from_qasm_file(m["_path"])
            pm, _, _ = B.exact_joint(mc)
            mut_c.append((m, mc, pm, B.b_ideal(p_ref, pm), B.tvd(p_ref, pm)))
        except Exception as e:
            errors.append({"stage": "load_mutant", "circuit_id": cid, "mutant_id": m["mutant_id"], "error": repr(e)})

    def case(kind, left, right, pl, pr, ctx, transform, seed, extra):
        r = dict(base); r.update(case_type=kind, transform=transform, compiler_seed=seed)
        r["left_sig"] = sig_hash(left); r["right_sig"] = sig_hash(right)
        r["representation_changed"] = signature(left) != signature(right)
        for k, v in stats(left).items(): r[f"left_{k}"] = v
        for k, v in stats(right).items(): r[f"right_{k}"] = v
        r["tv_exact"] = B.tvd(pl, pr); r["B_ideal"] = B.b_ideal(pl, pr)
        r["observationally_equivalent_1e_8"] = r["tv_exact"] <= TV_TOL
        r["behavior_change_0_95"] = r["B_ideal"] < 0.95
        r.update(extra)
        try:
            s, tm = B.score_pair_timed(left, right, ctx)
            for k in METRICS:
                r[f"score_{k}"] = s[k]; r[f"time_s_{k}"] = tm[k]
            r["metric_status"] = "COMPLETED"; r["metric_error"] = ""
        except Exception as e:
            r["metric_status"] = "ERROR"; r["metric_error"] = repr(e)[:300]
        rows.append(r)

    for cfg in configs:
        comp = {}
        for seed in seeds:
            try:
                t0 = time.perf_counter(); tc = compile_circuit(qc, cfg, seed); cms = 1000 * (time.perf_counter() - t0)
                t0 = time.perf_counter(); pt, _, rmap = B.exact_joint(tc, True, n); ems = 1000 * (time.perf_counter() - t0)
            except Exception as e:
                errors.append({"stage": "compile_reference", "circuit_id": cid, "transform": cfg, "compiler_seed": seed,
                               "error": repr(e), "trace": traceback.format_exc()[-800:]})
                continue
            tvr = B.tvd(p_ref, pt)
            if tvr > TV_TOL:
                errors.append({"stage": "reference_behaviour_changed_by_compiler", "circuit_id": cid, "transform": cfg,
                               "compiler_seed": seed, "tv": tvr})
                continue
            comp[seed] = (tc, pt, rmap)
            case("compiler_benign_cross_stage", qc, tc, p_ref, pt, ctx_ref, cfg, seed,
                 {"source_id": "reference", "compile_ms": cms, "exact_ms": ems, "readout_map": " ".join(map(str, rmap)),
                  "identity_return": signature(tc) == signature(qc)})
            ctx_t = B.ref_context(tc)
            for m, mc, pm, bo, tvo in mut_c:
                ex = {"source_id": m["mutant_id"], "mutation_operator": m["mutation_operator"], "severity": m["severity"],
                      "original_B_ideal": bo, "original_tv": tvo}
                try:
                    t0 = time.perf_counter(); tm_ = compile_circuit(mc, cfg, seed); mcms = 1000 * (time.perf_counter() - t0)
                    ptm, _, mmap = B.exact_joint(tm_, True, n)
                except Exception as e:
                    errors.append({"stage": "compile_mutant", "circuit_id": cid, "mutant_id": m["mutant_id"], "transform": cfg,
                                   "compiler_seed": seed, "error": repr(e)})
                    continue
                tvm = B.tvd(pm, ptm)
                if tvm > TV_TOL:
                    errors.append({"stage": "mutant_behaviour_changed_by_compiler", "circuit_id": cid, "mutant_id": m["mutant_id"],
                                   "transform": cfg, "compiler_seed": seed, "tv": tvm})
                    continue
                ex.update(compile_ms=mcms, readout_map=" ".join(map(str, mmap)), mutant_nonterminal=nonterminal_measure(mc))
                case("compiled_mutant_cross_stage", qc, tm_, p_ref, ptm, ctx_ref, cfg, seed, ex)
                case("compiled_mutant_stage_aligned", tc, tm_, pt, ptm, ctx_t, cfg, seed, ex)
        if len(seeds) > 1 and seeds[0] in comp:
            for s2 in seeds[1:]:
                if s2 in comp:
                    case("compiler_benign_stage_aligned", comp[seeds[0]][0], comp[s2][0], comp[seeds[0]][1], comp[s2][1],
                         B.ref_context(comp[seeds[0]][0]), cfg, f"{seeds[0]}:{s2}", {"source_id": "reference"})
    # original (uncompiled) pairs C vs M(C), scored the same way, for continuity with the study
    for m, mc, pm, bo, tvo in mut_c:
        case("original_mutant", qc, mc, p_ref, pm, ctx_ref, "none", "", {"source_id": m["mutant_id"],
             "mutation_operator": m["mutation_operator"], "severity": m["severity"], "original_B_ideal": bo})
    part.parent.mkdir(parents=True, exist_ok=True)
    keys = sorted(set().union(*(r.keys() for r in rows))) if rows else ["none"]
    with open(part, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows)
    json.dump(errors, open(errf, "w"), indent=1)
    return cid, f"{len(rows)} cases, {len(errors)} errors, {time.time() - t_ref0:.0f}s"


def main():
    a = cli()
    refs = load_manifest(a.references)
    muts = load_manifest(a.mutants) if a.mutants else []
    if a.only:
        refs = [r for r in refs if r["circuit_id"] in a.only]
    by = {}
    for m in muts:
        by.setdefault(m["circuit_id"], []).append(m)
    a.output.mkdir(parents=True, exist_ok=True)
    import paper_bridge as B
    B.warm_unitary_cache()  # create the frozen cache file once, before workers start
    jobs = [(r, by.get(r["circuit_id"], []), a.configs, a.seeds, a.output) for r in refs]
    jobs.sort(key=lambda j: -int(j[0].get("gates", 0)) * (1 + len(j[1])))  # largest first
    t0 = time.time()
    if a.workers > 1:
        from multiprocessing import get_context
        with get_context("fork").Pool(a.workers, maxtasksperchild=1) as pool:
            for cid, msg in pool.imap_unordered(run_reference, jobs):
                print(f"[{time.time() - t0:7.0f}s] {cid}: {msg}", flush=True)
    else:
        for j in jobs:
            cid, msg = run_reference(j); print(f"[{time.time() - t0:7.0f}s] {cid}: {msg}", flush=True)
    import qiskit, numpy, scipy, pandas as pd
    parts = sorted((a.output / "parts").glob("*.csv"))
    df = pd.concat([pd.read_csv(p) for p in parts], ignore_index=True)
    df.to_csv(a.output / "cases.csv", index=False)
    errs = []
    for p in sorted((a.output / "parts").glob("*.errors.json")):
        errs += json.load(open(p))
    json.dump(errs, open(a.output / "errors.json", "w"), indent=1)
    meta = {"run_utc": __import__("datetime").datetime.utcnow().isoformat(), "python": sys.version.split()[0],
            "qiskit": qiskit.__version__, "numpy": numpy.__version__, "scipy": scipy.__version__, "platform": platform.platform(),
            "reference_manifest_sha256": hashlib.sha256(a.references.read_bytes()).hexdigest(),
            "mutant_manifest_sha256": hashlib.sha256(a.mutants.read_bytes()).hexdigest() if a.mutants else None,
            "bridge_sha256": hashlib.sha256((Path(__file__).parent / "paper_bridge.py").read_bytes()).hexdigest(),
            "runner_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            "configs": a.configs, "seeds": a.seeds, "tv_tolerance": TV_TOL, "n_references": len(refs),
            "n_cases": len(df), "n_errors": len(errs), "wall_seconds": round(time.time() - t0, 1)}
    json.dump(meta, open(a.output / "run_metadata.json", "w"), indent=2)
    print(json.dumps(meta, indent=2))


if __name__ == "__main__":
    main()

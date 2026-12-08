#!/usr/bin/env python3
"""Pilot Qiskit compilation controls for the Multi-View Validation manuscript.

Requires: qiskit==2.3.1, numpy, scipy, and ORIGINAL metric implementations
through --metric-adapter. A feasibility-only run does not claim metric results.

Only uses original, externally supplied reference/mutant QASM. Does not create,
modify, or tune paper's SIS/CISS implementations, controls, or mutation process.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import math
import platform
import sys
import time
from collections import defaultdict
from pathlib import Path

METRICS = ("SIS", "CISS", "GSS", "EJS", "GES", "GED")
SEEDS = (0, 17)
CONFIGS = ("optimize_1", "optimize_3", "basis_translate", "line_route_1")
TV_TOLERANCE = 1e-8


def cli() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--references", required=True, type=Path,
                        help="CSV: circuit_id,algorithm_id,family,qasm_path. Freeze rows before running.")
    parser.add_argument("--mutants", type=Path,
                        help="Optional CSV: circuit_id,mutant_id,mutation_operator,severity,qasm_path.")
    parser.add_argument("--metric-adapter", type=Path,
                        help="User-written bridge to the *original* metric code: score_pair(ref,candidate).")
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--max-references", type=int, default=10)
    parser.add_argument("--max-mutants-per-reference", type=int, default=5)
    parser.add_argument("--configs", nargs="+", choices=CONFIGS, default=list(CONFIGS))
    parser.add_argument("--seeds", nargs="+", type=int, default=list(SEEDS))
    return parser.parse_args()


def file_sha256(path: Path) -> str:
    hasher = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(65536), b""):
            hasher.update(block)
    return hasher.hexdigest()


def load_manifest(path: Path, required: tuple[str, ...]) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        missing = set(required).difference(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path} missing columns {sorted(missing)}")
        result = []
        for i, item in enumerate(reader, 2):
            if not all((item.get(field) or "").strip() for field in required):
                raise ValueError(f"{path}:{i} has empty required fields")
            item = {k: v.strip() if isinstance(v, str) else v for k, v in item.items()}
            item["_resolved_path"] = str((path.parent / item["qasm_path"]).resolve())
            if not Path(item["_resolved_path"]).is_file():
                raise FileNotFoundError(f"{path}:{i}: {item['qasm_path']}")
            result.append(item)
    return result


def load_adapter(path: Path | None):
    if path is None:
        return None
    if not path.is_file():
        raise FileNotFoundError(path)
    spec = importlib.util.spec_from_file_location("official_metric_adapter", str(path.resolve()))
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot import adapter {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    scorer = getattr(module, "score_pair", None)
    if not callable(scorer):
        raise TypeError("metric adapter must export score_pair(reference_qc,candidate_qc) -> dict")
    return scorer


def ensure_terminal_measurements(qc):
    """Support original paper's unitary compatible pilot subset only."""
    circuit = qc.copy()
    first_measure = False
    for inst in circuit.data:
        name = inst.operation.name
        if name == "measure":
            first_measure = True
        elif first_measure and name != "barrier":
            raise ValueError(f"nonterminal operation {name} after measurement")
        elif name in {"reset", "if_else", "for_loop", "while_loop", "switch_case"}:
            raise ValueError(f"pilot excludes non-unitary/dynamic operation: {name}")
    if not first_measure:
        circuit.measure_all()
    return circuit


def instruction_signature(qc):
    seq = []
    for ins in qc.data:
        qs = tuple(qc.find_bit(q).index for q in ins.qubits)
        cs = tuple(qc.find_bit(c).index for c in ins.clbits)
        params = tuple(str(p) for p in ins.operation.params)
        seq.append((ins.operation.name, qs, cs, params))
    return tuple(seq)


def exact_output_probs(qc, np, Statevector):
    """All-zero-input probabilities in declared classical-bit order.

    Terminal measurements only. Uses the *actual* output bit mapping of each
    compiled circuit, not physical qubit order, to accommodate routing/layout.
    """
    measure_map = []
    for inst in qc.data:
        if inst.operation.name == "measure":
            if len(inst.qubits) != 1 or len(inst.clbits) != 1:
                raise ValueError("unexpected measure arity")
            measure_map.append((qc.find_bit(inst.qubits[0]).index,
                                qc.find_bit(inst.clbits[0]).index))
    if not measure_map:
        raise ValueError("expected terminal classical measurements")
    stripped = qc.remove_final_measurements(inplace=False)
    if any(ins.operation.name == "measure" for ins in stripped.data):
        raise ValueError("a nonterminal measurement remains after stripping final measurements")
    # Barriers have no effect on the state.
    state = Statevector.from_instruction(stripped)
    probs = np.asarray(state.probabilities(), dtype=float)
    result = np.zeros(2 ** qc.num_clbits, dtype=float)
    for basis_index, probability in enumerate(probs):
        if probability <= 0:
            continue
        observed = 0
        for qubit_index, classical_index in measure_map:
            observed |= ((basis_index >> qubit_index) & 1) << classical_index
        result[observed] += probability
    if not np.isclose(result.sum(), 1.0, atol=1e-9):
        raise ArithmeticError(f"output probability sums to {result.sum()}")
    return result / result.sum()


def total_variation(p, q, np):
    if p.shape != q.shape:
        raise ValueError(f"Incomparable classical output register sizes: {p.shape} vs {q.shape}")
    return float(0.5 * np.abs(p - q).sum())


def ois_exact(p, q, jensenshannon):
    value = 1.0 - float(jensenshannon(p, q, base=2.0))
    if not math.isfinite(value):
        raise ValueError("nonfinite exact output similarity")
    return value


def compile_circuit(qc, name, seed, qiskit_transpile, CouplingMap):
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
        # Both directions are allowed: coupling conditions do not manufacture
        # unidirectional hardware restrictions.
        edges = [(i, i + 1) for i in range(qc.num_qubits - 1)]
        edges += [(j, i) for i, j in edges]
        kw.update(optimization_level=1, basis_gates=["rz", "sx", "x", "cx"],
                  coupling_map=CouplingMap(edges),
                  layout_method="sabre", routing_method="sabre")
    else:
        raise ValueError(f"unknown compiler transformation {name}")
    return qiskit_transpile(qc, **kw)


def make_case(kind, circuit_id, algorithm_id, family, transform, seed,
              left, right, left_p, right_p, np, jensenshannon,
              scorer, **extras):
    tv = total_variation(left_p, right_p, np)
    row = {
        "case_type": kind,
        "circuit_id": circuit_id,
        "algorithm_id": algorithm_id,
        "family": family,
        "transform": transform,
        "compiler_seed": seed,
        "qref": left.num_qubits,
        "qcandidate": right.num_qubits,
        "two_sided_observation_tv": tv,
        "ois_exact": ois_exact(left_p, right_p, jensenshannon),
        "behavioral_change_at_0_95": ois_exact(left_p, right_p, jensenshannon) < 0.95,
        "observationally_equivalent_1e_8": tv <= TV_TOLERANCE,
        "circuit_representation_changed": instruction_signature(left) != instruction_signature(right),
        "reference_operations": len(left.data),
        "candidate_operations": len(right.data),
        "metric_status": "NOT_AVAILABLE" if scorer is None else "PENDING",
        "metric_error": "",
    }
    row.update(extras)
    if scorer is not None:
        try:
            values = scorer(left, right)
            if not isinstance(values, dict):
                raise TypeError("score_pair must return a dictionary")
            for metric in METRICS:
                if metric not in values:
                    raise KeyError(f"score_pair missing {metric}")
                score = float(values[metric])
                if not math.isfinite(score) or not (0.0 <= score <= 1.0):
                    raise ValueError(f"invalid {metric}={score}")
                row[f"score_{metric}"] = score
            row["metric_status"] = "COMPLETED"
        except Exception as exc:
            row["metric_status"] = "ERROR"
            row["metric_error"] = f"{type(exc).__name__}: {str(exc)[:300]}"
    return row


def write_csv(path, records):
    keys = sorted(set().union(*(row.keys() for row in records))) if records else []
    with path.open("w", encoding="utf-8", newline="") as handle:
        if not keys:
            handle.write("NO_EXECUTED_CASES\n")
            return
        writer = csv.DictWriter(handle, fieldnames=keys, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(records)


def run():
    args = cli()
    if args.max_references < 1 or args.max_mutants_per_reference < 0:
        raise ValueError("invalid selection budget")
    if len(set(args.seeds)) != len(args.seeds):
        raise ValueError("duplicate compiler seed")
    if not set(args.configs).issubset(CONFIGS):
        raise ValueError("unknown compiler config")
    args.output.mkdir(parents=True, exist_ok=True)
    references = load_manifest(args.references, ("circuit_id", "algorithm_id", "family", "qasm_path"))
    references = references[:args.max_references]  # Manifest preselected and frozen by authors.
    mutants = [] if args.mutants is None else load_manifest(
        args.mutants, ("circuit_id", "mutant_id", "mutation_operator", "severity", "qasm_path"))
    mutants_by_ref = defaultdict(list)
    for mutant in mutants:
        mutants_by_ref[mutant["circuit_id"]].append(mutant)
    for key in mutants_by_ref:
        mutants_by_ref[key] = mutants_by_ref[key][:args.max_mutants_per_reference]

    # Import the pinned scientific stack only after validating the manifests.
    import numpy as np
    import qiskit
    from scipy.spatial.distance import jensenshannon
    from qiskit import QuantumCircuit, transpile
    from qiskit.transpiler import CouplingMap
    from qiskit.quantum_info import Statevector
    scorer = load_adapter(args.metric_adapter)

    results = []
    errors = []
    started = time.monotonic()
    for ref in references:
        cid = ref["circuit_id"]
        aid = ref["algorithm_id"]
        fam = ref["family"]
        try:
            qc = ensure_terminal_measurements(QuantumCircuit.from_qasm_file(ref["_resolved_path"]))
            p_orig = exact_output_probs(qc, np, Statevector)
        except Exception as exc:
            errors.append({"case_type": "reference_failed", "circuit_id": cid,
                           "error": f"{type(exc).__name__}: {exc}"})
            continue
        raw_mutants = []
        for mutant in mutants_by_ref.get(cid, []):
            try:
                mc = ensure_terminal_measurements(QuantumCircuit.from_qasm_file(mutant["_resolved_path"]))
                mp = exact_output_probs(mc, np, Statevector)
                if mp.shape != p_orig.shape:
                    raise ValueError("mutant output classical registers differ from reference")
                raw_mutants.append((mutant, mc, mp))
            except Exception as exc:
                errors.append({"case_type": "mutant_failed", "circuit_id": cid,
                               "mutant_id": mutant["mutant_id"],
                               "error": f"{type(exc).__name__}: {exc}"})

        for config in args.configs:
            compiled_refs = {}
            compiled_probs = {}
            for seed in args.seeds:
                t0 = time.monotonic()
                try:
                    tc = compile_circuit(qc, config, seed, transpile, CouplingMap)
                    tp = exact_output_probs(tc, np, Statevector)
                    if total_variation(p_orig, tp, np) > TV_TOLERANCE:
                        raise ValueError("compiler changed evaluated reference output behavior")
                    compiled_refs[seed], compiled_probs[seed] = tc, tp
                    results.append(make_case("compiler_benign_cross_stage", cid, aid, fam,
                               config, seed, qc, tc, p_orig, tp, np, jensenshannon, scorer,
                               source_id="reference", compile_ms=round(1000*(time.monotonic()-t0), 3)))
                except Exception as exc:
                    errors.append({"case_type": "compiler_reference_failed", "circuit_id": cid,
                                   "transform": config, "compiler_seed": seed,
                                   "error": f"{type(exc).__name__}: {exc}"})
                    continue
                for mutant, mc, mp in raw_mutants:
                    try:
                        tm = compile_circuit(mc, config, seed, transpile, CouplingMap)
                        tmp = exact_output_probs(tm, np, Statevector)
                        if total_variation(mp, tmp, np) > TV_TOLERANCE:
                            raise ValueError("compiler changed evaluated mutant output behavior")
                        old_ois = ois_exact(p_orig, mp, jensenshannon)
                        row_more = dict(source_id=mutant["mutant_id"],
                                        mutation_operator=mutant["mutation_operator"],
                                        severity=mutant["severity"],
                                        original_ois_exact=old_ois,
                                        original_behavior_change_at_0_95=(old_ois < 0.95))
                        results.append(make_case("compiled_mutant_cross_stage", cid, aid, fam,
                                       config, seed, qc, tm, p_orig, tmp, np, jensenshannon,
                                       scorer, **row_more))
                        results.append(make_case("compiled_mutant_stage_aligned", cid, aid, fam,
                                       config, seed, tc, tm, tp, tmp, np, jensenshannon,
                                       scorer, **row_more))
                    except Exception as exc:
                        errors.append({"case_type": "compiler_mutant_failed", "circuit_id": cid,
                                       "mutant_id": mutant["mutant_id"],
                                       "transform": config, "compiler_seed": seed,
                                       "error": f"{type(exc).__name__}: {exc}"})
            if len(compiled_refs) > 1:
                # Stage-aligned benign comparisons between compilation seeds.
                primary_seed = args.seeds[0]
                if primary_seed in compiled_refs:
                    for alternate_seed in args.seeds[1:]:
                        if alternate_seed not in compiled_refs:
                            continue
                        results.append(make_case("compiler_benign_stage_aligned", cid, aid, fam,
                                   config, f"{primary_seed}:{alternate_seed}",
                                   compiled_refs[primary_seed], compiled_refs[alternate_seed],
                                   compiled_probs[primary_seed], compiled_probs[alternate_seed],
                                   np, jensenshannon, scorer,
                                   source_id="reference", compile_ms=""))
    write_csv(args.output / "pilot_cases.csv", results)
    (args.output / "pilot_errors.json").write_text(json.dumps(errors, indent=2) + "\n", encoding="utf-8")
    metadata = {
        "source": "new experimental extension; not part of paper's prior reported data",
        "run_utc": __import__("datetime").datetime.now(__import__("datetime").timezone.utc).isoformat(),
        "qiskit": qiskit.__version__, "numpy": np.__version__,
        "python": sys.version.split()[0], "platform": platform.platform(),
        "reference_manifest_sha256": file_sha256(args.references),
        "mutant_manifest_sha256": file_sha256(args.mutants) if args.mutants else None,
        "metric_adapter_sha256": file_sha256(args.metric_adapter) if args.metric_adapter else None,
        "reference_rows_selected": len(references), "mutant_rows_supplied": len(mutants),
        "configs": args.configs, "seeds": args.seeds,
        "tv_tolerance": TV_TOLERANCE, "n_cases": len(results),
        "n_errors": len(errors), "runtime_seconds": round(time.monotonic() - started, 3),
        "original_metric_implementations_available": scorer is not None,
        "scientific_status": "PILOT_FEASIBILITY_ONLY" if scorer is None else "PILOT_PENDING_FULL_ANALYSIS",
    }
    (args.output / "run_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: metadata[k] for k in
          ("n_cases", "n_errors", "runtime_seconds", "scientific_status")}, indent=2))
    if not results:
        raise SystemExit("NO_EXECUTED_CASES: check pilot_errors.json; no scientific inference")


if __name__ == "__main__":
    run()

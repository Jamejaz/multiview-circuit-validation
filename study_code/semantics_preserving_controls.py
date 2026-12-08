import os
import random
import numpy as np
import pandas as pd

from scipy.spatial.distance import jensenshannon

from qiskit import QuantumCircuit
from qiskit.quantum_info import Statevector, Operator, state_fidelity
from qiskit.circuit import CircuitInstruction
from qiskit.circuit.library import (
    XGate,
    HGate,
    SGate,
    SdgGate,
    CXGate,
    SwapGate,
)

import metric_pipeline as m


# PATHS

CIRCUIT_DIR = r"data/QASMBench"

OUTPUT_DIR = r"results/semantics_preserving_exact"

os.makedirs(OUTPUT_DIR, exist_ok=True)


# CONFIG

SEED = 42
REPEATS = 3
THRESHOLD = 0.95

# Exact statevector simulation is exponential.
# Keep this aligned with the paper's OIS-compatible upper bound.
MAX_QUBITS_EXACT = 14

FIDELITY_TOL = 1e-10
JSD_TOL = 1e-10

random.seed(SEED)
np.random.seed(SEED)


# CLEAN UNITARY CORE

def make_unitary_core(qc):
    """
    Build a unitary-only circuit from a QASM circuit.

    We remove measurements and barriers because they are not part of the
    unitary behavior being compared. We reject circuits containing reset or
    unsupported non-unitary operations because exact statevector equivalence
    would not be valid for them.
    """

    core = QuantumCircuit(qc.num_qubits)

    skipped_ops = []
    unsupported_ops = []

    for inst in qc.data:
        op = inst.operation
        name = op.name.lower()

        # Measurements and barriers are representation/execution artifacts.
        # They are removed for exact unitary comparison.
        if name in {"measure", "barrier"}:
            skipped_ops.append(name)
            continue

        # Reset is non-unitary. Do not silently remove it.
        if name == "reset":
            unsupported_ops.append(name)
            continue

        # Delay and other non-unitary/control-flow instructions are out of scope.
        if name in {"delay", "snapshot", "save_statevector", "save_density_matrix"}:
            unsupported_ops.append(name)
            continue

        # Verify the operation is unitary.
        try:
            Operator(op)
        except Exception:
            unsupported_ops.append(name)
            continue

        qids = [qc.find_bit(q).index for q in inst.qubits]

        try:
            core.append(op.copy(), qids)
        except Exception:
            unsupported_ops.append(name)

    if unsupported_ops:
        return None, {
            "status": "unsupported_nonunitary_or_unknown_ops",
            "skipped_ops": sorted(set(skipped_ops)),
            "unsupported_ops": sorted(set(unsupported_ops)),
        }

    if len(core.data) == 0:
        return None, {
            "status": "empty_unitary_core",
            "skipped_ops": sorted(set(skipped_ops)),
            "unsupported_ops": sorted(set(unsupported_ops)),
        }

    return core, {
        "status": "ok",
        "skipped_ops": sorted(set(skipped_ops)),
        "unsupported_ops": [],
    }


# SEMANTICS-PRESERVING INSERTIONS

def insert_single_qubit_pair(qc, gate1, gate2):
    q = qc.copy()

    if q.num_qubits < 1:
        return q

    pos = random.randint(0, len(q.data))
    qb = random.randint(0, q.num_qubits - 1)

    q.data.insert(
        pos,
        CircuitInstruction(gate1, qubits=[q.qubits[qb]])
    )

    q.data.insert(
        pos + 1,
        CircuitInstruction(gate2, qubits=[q.qubits[qb]])
    )

    return q


def insert_two_qubit_pair(qc, gate1, gate2):
    q = qc.copy()

    if q.num_qubits < 2:
        return q

    pos = random.randint(0, len(q.data))
    a, b = random.sample(range(q.num_qubits), 2)

    q.data.insert(
        pos,
        CircuitInstruction(gate1, qubits=[q.qubits[a], q.qubits[b]])
    )

    q.data.insert(
        pos + 1,
        CircuitInstruction(gate2, qubits=[q.qubits[a], q.qubits[b]])
    )

    return q


def make_semantics_preserving_variant(ref, control_type):
    """
    Each inserted pair is identity-equivalent by construction:
      X X = I
      H H = I
      S Sdg = I
      CX CX = I
      SWAP SWAP = I
    """

    if control_type == "XX_identity":
        return insert_single_qubit_pair(ref, XGate(), XGate())

    if control_type == "HH_identity":
        return insert_single_qubit_pair(ref, HGate(), HGate())

    if control_type == "S_Sdg_identity":
        return insert_single_qubit_pair(ref, SGate(), SdgGate())

    if control_type == "CX_CX_identity":
        return insert_two_qubit_pair(ref, CXGate(), CXGate())

    if control_type == "SWAP_SWAP_identity":
        return insert_two_qubit_pair(ref, SwapGate(), SwapGate())

    raise ValueError(f"Unknown control type: {control_type}")


# EXACT BEHAVIORAL COMPARISON

def exact_behavior_metrics(ref, test):
    """
    Computes exact statevector fidelity, exact JSD over output probabilities,
    exact OIS = 1 - exact JSD, and exact TVD.

    This is deterministic and does not use shots.
    """

    sv_ref = Statevector.from_instruction(ref)
    sv_test = Statevector.from_instruction(test)

    fidelity = float(state_fidelity(sv_ref, sv_test))

    p = np.asarray(sv_ref.probabilities(), dtype=float)
    q = np.asarray(sv_test.probabilities(), dtype=float)

    jsd = float(jensenshannon(p, q, base=2))
    tvd = float(0.5 * np.sum(np.abs(p - q)))
    exact_ois = float(1.0 - jsd)

    exact_preserved = (
        abs(1.0 - fidelity) <= FIDELITY_TOL
        and jsd <= JSD_TOL
        and tvd <= JSD_TOL
    )

    return {
        "Exact_Fidelity": round(fidelity, 12),
        "Exact_JSD": round(jsd, 12),
        "Exact_OIS": round(exact_ois, 12),
        "Exact_TVD": round(tvd, 12),
        "exact_behavior_preserved": bool(exact_preserved),
    }


# MAIN EXPERIMENT

def run_semantics_preserving_exact():
    # Override paths used inside metric_pipeline.py
    m.ROOT_FOLDER = CIRCUIT_DIR
    m.OUTPUT_DIR = OUTPUT_DIR

    circuits = m.load_filtered_circuits(m.ROOT_FOLDER)

    control_types = [
        "XX_identity",
        "HH_identity",
        "S_Sdg_identity",
        "CX_CX_identity",
        "SWAP_SWAP_identity",
    ]

    rows = []
    skipped_rows = []

    for name, qc_raw, size_cat in circuits:

        if qc_raw.num_qubits > MAX_QUBITS_EXACT:
            skipped_rows.append({
                "name": name,
                "size_category": size_cat,
                "qubits": qc_raw.num_qubits,
                "reason": f"too_many_qubits_for_exact_statevector({qc_raw.num_qubits})",
            })
            continue

        ref, clean_info = make_unitary_core(qc_raw)

        if ref is None:
            skipped_rows.append({
                "name": name,
                "size_category": size_cat,
                "qubits": qc_raw.num_qubits,
                "reason": clean_info["status"],
                "skipped_ops": ",".join(clean_info["skipped_ops"]),
                "unsupported_ops": ",".join(clean_info["unsupported_ops"]),
            })
            continue

        try:
            ref_graph = m.build_labeled_interaction_graph(ref)
        except Exception as e:
            skipped_rows.append({
                "name": name,
                "size_category": size_cat,
                "qubits": qc_raw.num_qubits,
                "reason": f"ref_graph_failed:{str(e)[:100]}",
            })
            continue

        for control_type in control_types:

            if control_type in ["CX_CX_identity", "SWAP_SWAP_identity"] and ref.num_qubits < 2:
                continue

            for repeat in range(REPEATS):
                test = make_semantics_preserving_variant(ref, control_type)

                try:
                    exact = exact_behavior_metrics(ref, test)
                except Exception as e:
                    skipped_rows.append({
                        "name": name,
                        "size_category": size_cat,
                        "qubits": ref.num_qubits,
                        "control_type": control_type,
                        "repeat": repeat,
                        "reason": f"exact_behavior_failed:{str(e)[:100]}",
                    })
                    continue

                try:
                    sis = m.compute_sis(ref, test)

                    (
                        igsl,
                        d_edge,
                        d_node,
                        d_order,
                        d_inter,
                        d_usage,
                        igsl_time,
                    ) = m.compute_igsl_with_time(ref, test, ref_graph=ref_graph)

                except Exception as e:
                    skipped_rows.append({
                        "name": name,
                        "size_category": size_cat,
                        "qubits": ref.num_qubits,
                        "control_type": control_type,
                        "repeat": repeat,
                        "reason": f"metric_failed:{str(e)[:100]}",
                    })
                    continue

                rows.append({
                    "name": name,
                    "size_category": size_cat,
                    "family": m.get_family(name),
                    "qubits": ref.num_qubits,
                    "original_gates": len(qc_raw.data),
                    "unitary_core_gates": len(ref.data),
                    "control_type": control_type,
                    "repeat": repeat,

                    "SIS": sis,
                    "IGSL": igsl,

                    "IGSL_edge_diff": d_edge,
                    "IGSL_node_diff": d_node,
                    "IGSL_order_diff": d_order,
                    "IGSL_interaction_diff": d_inter,
                    "IGSL_usage_diff": d_usage,
                    "IGSL_time_sec": igsl_time,

                    **exact,

                    "SIS_flag": sis < THRESHOLD,
                    "IGSL_flag": igsl < THRESHOLD,
                    "Exact_OIS_flag": exact["Exact_OIS"] < THRESHOLD,

                    "skipped_ops_from_raw": ",".join(clean_info["skipped_ops"]),
                })

    df = pd.DataFrame(rows)
    skipped = pd.DataFrame(skipped_rows)

    controls_csv = os.path.join(
        OUTPUT_DIR,
        "semantics_preserving_exact_controls.csv"
    )

    skipped_csv = os.path.join(
        OUTPUT_DIR,
        "semantics_preserving_exact_skipped.csv"
    )

    df.to_csv(controls_csv, index=False)
    skipped.to_csv(skipped_csv, index=False)

    print(f"\nSaved -> {controls_csv}")
    print(f"Saved -> {skipped_csv}")

    if df.empty:
        print("\nNo valid exact semantics-preserving cases were generated.")
        return

    exact_preserved = df[df["exact_behavior_preserved"] == True].copy()

    summary_rows = []

    for label, sub in [
        ("all_exact_control_cases", df),
        ("exact_behavior_preserved", exact_preserved),
    ]:
        if len(sub) == 0:
            continue

        summary_rows.append({
            "subset": label,
            "n": len(sub),

            "mean_SIS": round(float(sub["SIS"].mean()), 6),
            "mean_IGSL": round(float(sub["IGSL"].mean()), 6),

            "mean_Exact_Fidelity": round(float(sub["Exact_Fidelity"].mean()), 12),
            "mean_Exact_JSD": round(float(sub["Exact_JSD"].mean()), 12),
            "mean_Exact_OIS": round(float(sub["Exact_OIS"].mean()), 12),
            "mean_Exact_TVD": round(float(sub["Exact_TVD"].mean()), 12),

            "SIS_flag_pct": round(float(100.0 * sub["SIS_flag"].mean()), 2),
            "IGSL_flag_pct": round(float(100.0 * sub["IGSL_flag"].mean()), 2),
            "Exact_OIS_flag_pct": round(float(100.0 * sub["Exact_OIS_flag"].mean()), 2),

            "exact_behavior_preserved_pct": round(
                float(100.0 * sub["exact_behavior_preserved"].mean()),
                2
            ),
        })

    summary = pd.DataFrame(summary_rows)

    summary_csv = os.path.join(
        OUTPUT_DIR,
        "semantics_preserving_exact_summary.csv"
    )

    summary.to_csv(summary_csv, index=False)

    print(f"Saved -> {summary_csv}")
    print("\n=== EXACT SEMANTICS-PRESERVING SUMMARY ===")
    print(summary.to_string(index=False))

    per_operator = (
        df.groupby("control_type")
        .agg(
            n=("SIS", "count"),

            mean_SIS=("SIS", "mean"),
            mean_IGSL=("IGSL", "mean"),

            mean_Exact_Fidelity=("Exact_Fidelity", "mean"),
            mean_Exact_JSD=("Exact_JSD", "mean"),
            mean_Exact_OIS=("Exact_OIS", "mean"),
            mean_Exact_TVD=("Exact_TVD", "mean"),

            SIS_flag_pct=("SIS_flag", lambda x: 100.0 * x.mean()),
            IGSL_flag_pct=("IGSL_flag", lambda x: 100.0 * x.mean()),
            Exact_OIS_flag_pct=("Exact_OIS_flag", lambda x: 100.0 * x.mean()),

            exact_behavior_preserved_pct=(
                "exact_behavior_preserved",
                lambda x: 100.0 * x.mean()
            ),
        )
        .reset_index()
    )

    per_operator = per_operator.round({
        "mean_SIS": 6,
        "mean_IGSL": 6,
        "mean_Exact_Fidelity": 12,
        "mean_Exact_JSD": 12,
        "mean_Exact_OIS": 12,
        "mean_Exact_TVD": 12,
        "SIS_flag_pct": 2,
        "IGSL_flag_pct": 2,
        "Exact_OIS_flag_pct": 2,
        "exact_behavior_preserved_pct": 2,
    })

    per_operator_csv = os.path.join(
        OUTPUT_DIR,
        "semantics_preserving_exact_by_operator.csv"
    )

    per_operator.to_csv(per_operator_csv, index=False)

    print(f"Saved -> {per_operator_csv}")
    print("\n=== EXACT BY CONTROL TYPE ===")
    print(per_operator.to_string(index=False))

    print("\nDONE")
    print("=" * 74)
    print("Outputs:")
    print(f"  {controls_csv}")
    print(f"  {summary_csv}")
    print(f"  {per_operator_csv}")
    print(f"  {skipped_csv}")


if __name__ == "__main__":
    run_semantics_preserving_exact()
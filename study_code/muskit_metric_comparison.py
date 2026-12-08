"""
External Muskit comparison for SIS, CISS (unchanged IGS-L computation),
and Muskit's published output-oracle results.

The SIS and IGS-L formulas are copied from metric_pipeline.py. CISS is the
paper name of IGS-L; the calculation and weights are unchanged.

Primary outputs
1. muskit_metric_comparison.csv
   One row per mutant with SIS, CISS, published-distribution OIS, Muskit
   oracle-impact rates, mutation metadata, component values, and runtimes.
2. muskit_input_level_ois.csv
   Published-distribution OIS/JSD/TVD for each specification-covered input.
3. muskit_summary_by_program_operator.csv
4. muskit_spearman_correlations.csv
5. muskit_exclusions.csv
6. muskit_dataset_audit.csv

Methodological choice
Muskit's testResults.txt can include inputs not present in the corresponding
program specification. The primary comparison therefore uses the columns
ending in ``_spec``. These include only inputs covered by the program's
published specification. The script also preserves all-reported rates for
transparency.
"""

from __future__ import annotations

import argparse
import ast
import difflib
import math
import os
import re
import sys
import time
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Iterable, Iterator, List, Mapping, Optional, Sequence, Tuple

import networkx as nx
import numpy as np
import pandas as pd
from scipy.spatial.distance import jensenshannon
from scipy.stats import spearmanr
from tqdm import tqdm

try:
    import qiskit
    from qiskit import ClassicalRegister, QuantumCircuit, QuantumRegister
    from qiskit.converters import circuit_to_dag
    from qiskit.quantum_info import Operator

    QISKIT_AVAILABLE = True
except ImportError:
    QISKIT_AVAILABLE = False
    QuantumCircuit = Any  # type: ignore[assignment,misc]


# CONFIGURATION

DEFAULT_DATASET_ROOT = Path(
    r"."
    r"\Data_set\muskit\Experimental Data"
)

DEFAULT_OUTPUT_DIR = DEFAULT_DATASET_ROOT.parent / "muskit_comparison_outputs"

SIS_THRESHOLD = 0.95
CISS_THRESHOLD = 0.95
OIS_THRESHOLD = 0.95

# SIS weights, unchanged from the core implementation.
WG, WD, WC, WT = 0.25, 0.25, 0.25, 0.25

# IGS-L weights, unchanged. The output name CISS is only a neutral rename.
W_EDGE = 0.15
W_NODE = 0.35
W_ORDER = 0.20
W_INTERACTION = 0.20
W_USAGE = 0.10

if not np.isclose(W_EDGE + W_NODE + W_ORDER + W_INTERACTION + W_USAGE, 1.0):
    raise RuntimeError("CISS/IGS-L weights must sum to 1.0")

GATE_FAMILIES = [
    "h", "x", "y", "z", "s", "sdg", "t", "tdg",
    "rx", "ry", "rz", "sx",
    "cx", "cz", "swap", "ccx",
    "measure", "reset", "other",
]
GATE_TO_IDX = {gate: index for index, gate in enumerate(GATE_FAMILIES)}
FINGERPRINT_DIM = len(GATE_FAMILIES) + 6 + 5
_UNITARY_CACHE: Dict[Tuple[Any, ...], np.ndarray] = {}


@dataclass(frozen=True)
class SubjectConfig:
    program: str
    original_file: str
    mutant_directory: str
    specification_file: str
    clean_results_file: str = "cleanResults.txt"
    test_results_file: str = "testResults.txt"


SUBJECTS: Tuple[SubjectConfig, ...] = (
    SubjectConfig(
        program="CE",
        original_file="CE_program.py",
        mutant_directory="Mutants",
        specification_file="CE_test_oracle.txt",
    ),
    SubjectConfig(
        program="IQFT",
        original_file="IQFT.py",
        mutant_directory="Mutants",
        specification_file="IQFT_test_oracle.txt",
    ),
    SubjectConfig(
        program="LittleBV",
        original_file="LittleBV_program.py",
        mutant_directory="LittleBVMutants",
        specification_file="BV_test_oracle.txt",
    ),
    SubjectConfig(
        program="QRAM",
        original_file="QRAM_program.py",
        mutant_directory="AllMutants",
        specification_file="QR_test_oracle.txt",
    ),
)


# GENERAL HELPERS


def canonical_mutant_name(value: str) -> str:
    """Normalize names across Python files, cleanResults, and testResults."""
    name = Path(value.strip()).name
    if name.lower().endswith(".py"):
        name = name[:-3]
    return re.sub(r"\s+", "", name).lower()


def safe_float(value: str) -> Optional[float]:
    try:
        result = float(value)
    except (TypeError, ValueError):
        return None
    return result


def normalize_distribution(values: np.ndarray) -> Optional[np.ndarray]:
    values = np.asarray(values, dtype=float)
    values = np.where(np.isfinite(values), values, 0.0)
    values = np.clip(values, 0.0, None)
    total = float(values.sum())
    if total <= 0.0:
        return None
    return values / total


def ensure_output_directory(path: Path) -> None:
    path.mkdir(parents=True, exist_ok=True)


def serialize_error(exc: BaseException, maximum: int = 400) -> str:
    text = f"{type(exc).__name__}: {exc}"
    return text[:maximum]


# LEGACY QISKIT COMPATIBILITY AND CIRCUIT LOADING


def install_legacy_qiskit_aliases() -> None:
    """Provide methods used by the legacy Muskit programs on modern Qiskit."""
    if not QISKIT_AVAILABLE:
        return

    if not hasattr(QuantumCircuit, "mct"):
        def mct_alias(self: QuantumCircuit, controls: Any, target: Any, *args: Any, **kwargs: Any) -> Any:
            return self.mcx(controls, target)
        setattr(QuantumCircuit, "mct", mct_alias)

    if not hasattr(QuantumCircuit, "cu1"):
        def cu1_alias(self: QuantumCircuit, theta: float, control: Any, target: Any, *args: Any, **kwargs: Any) -> Any:
            return self.cp(theta, control, target)
        setattr(QuantumCircuit, "cu1", cu1_alias)

    if not hasattr(QuantumCircuit, "u1"):
        def u1_alias(self: QuantumCircuit, theta: float, qubit: Any, *args: Any, **kwargs: Any) -> Any:
            return self.p(theta, qubit)
        setattr(QuantumCircuit, "u1", u1_alias)


def load_circuit_from_python(path: Path) -> QuantumCircuit:
    """
    Execute a Muskit circuit-definition file and return its ``qc`` object.

    Muskit explicitly requires sequential circuit files without functions or a
    main routine. The downloaded experimental files satisfy that contract.
    """
    if not QISKIT_AVAILABLE:
        raise RuntimeError(
            "Qiskit is not installed. Run: pip install qiskit numpy pandas scipy networkx tqdm"
        )

    install_legacy_qiskit_aliases()
    source = path.read_text(encoding="utf-8-sig", errors="replace")

    namespace: Dict[str, Any] = {
        "__name__": "__muskit_circuit__",
        "__file__": str(path),
        "math": math,
        "pi": math.pi,
        "qiskit": qiskit,
        "QuantumCircuit": QuantumCircuit,
        "QuantumRegister": QuantumRegister,
        "ClassicalRegister": ClassicalRegister,
    }

    code = compile(source, str(path), "exec")
    exec(code, namespace, namespace)

    circuit = namespace.get("qc")
    if not isinstance(circuit, QuantumCircuit):
        raise ValueError("The file did not create a QuantumCircuit named 'qc'.")

    # The downloaded subjects normally do not include measurements. Keeping
    # this guard makes metric computation robust if a file does include them.
    try:
        circuit = circuit.remove_final_measurements(inplace=False)
    except Exception:
        circuit = circuit.copy()

    return circuit


# SIS, UNCHANGED FORMULA


def dag_feature_vector(circuit: QuantumCircuit) -> np.ndarray:
    dag = circuit_to_dag(circuit)
    nodes = list(dag.topological_op_nodes())

    if nodes:
        indegree = np.array([len(list(dag.predecessors(node))) for node in nodes], dtype=float)
        outdegree = np.array([len(list(dag.successors(node))) for node in nodes], dtype=float)
    else:
        indegree = np.array([0.0])
        outdegree = np.array([0.0])

    gate_count = len(circuit.data)
    cx_count = int(circuit.count_ops().get("cx", 0))

    return np.array(
        [
            float(len(nodes)),
            float(gate_count),
            float(circuit.depth() or 0),
            float(cx_count),
            float(cx_count) / max(gate_count, 1),
            float(np.mean(indegree)),
            float(np.mean(outdegree)),
            float(np.max(indegree)),
            float(np.max(outdegree)),
        ],
        dtype=float,
    )


def compute_sis_with_components(
    reference: QuantumCircuit,
    mutant: QuantumCircuit,
    wg: float = WG,
    wd: float = WD,
    wc: float = WC,
    wt: float = WT,
) -> Dict[str, float]:
    def normalized_difference(test_value: float, reference_value: float) -> float:
        return abs(test_value - reference_value) / max(reference_value, 1.0)

    start = time.perf_counter()

    reference_depth = float(reference.depth() or 0)
    mutant_depth = float(mutant.depth() or 0)
    reference_cx = float(reference.count_ops().get("cx", 0))
    mutant_cx = float(mutant.count_ops().get("cx", 0))

    d_gate = normalized_difference(float(len(mutant.data)), float(len(reference.data)))
    d_depth = normalized_difference(mutant_depth, reference_depth)
    d_cx = normalized_difference(mutant_cx, reference_cx)

    vector_reference = dag_feature_vector(reference)
    vector_mutant = dag_feature_vector(mutant)
    d_dag = float(
        np.sum(np.abs(vector_mutant - vector_reference))
        / (np.sum(np.abs(vector_reference)) + 1e-9)
    )

    delta = wg * d_gate + wd * d_depth + wc * d_cx + wt * d_dag
    score = float(np.clip(1.0 - delta, 0.0, 1.0))
    runtime = time.perf_counter() - start

    return {
        "SIS": round(score, 6),
        "SIS_deviation": round(1.0 - score, 6),
        "SIS_gate_diff": round(float(d_gate), 6),
        "SIS_depth_diff": round(float(d_depth), 6),
        "SIS_cx_diff": round(float(d_cx), 6),
        "SIS_dag_diff": round(float(d_dag), 6),
        "SIS_time_sec": round(float(runtime), 8),
    }


# CISS, THE UNCHANGED IGS-L CALCULATION


def gate_family(name: str) -> str:
    normalized = name.lower()
    if normalized in GATE_TO_IDX:
        return normalized
    if normalized in {"u", "u1", "u2", "u3", "p", "id"}:
        return "other"
    return "other"


def gate_unitary_fingerprint(gate: Any) -> np.ndarray:
    try:
        key: Tuple[Any, ...] = (gate.name, tuple(float(parameter) for parameter in gate.params))
    except Exception:
        key = (getattr(gate, "name", type(gate).__name__),)

    if key in _UNITARY_CACHE:
        return _UNITARY_CACHE[key]

    try:
        unitary = Operator(gate).data
        dimension = unitary.shape[0]
        real = unitary.real
        imaginary = unitary.imag

        fingerprint = np.array(
            [
                float(np.trace(real)),
                float(np.linalg.norm(unitary - np.eye(dimension))),
                float(np.sum(np.abs(imaginary))),
                float(np.max(np.abs(real))),
                float(np.max(np.abs(imaginary))),
                float(np.sum(np.abs(real - np.diag(np.diag(real))))),
            ],
            dtype=float,
        )
    except Exception:
        fingerprint = np.zeros(6, dtype=float)

    _UNITARY_CACHE[key] = fingerprint
    return fingerprint


def node_feature_vector(circuit: QuantumCircuit, node: Any) -> np.ndarray:
    qubit_indices = tuple(circuit.find_bit(qubit).index for qubit in node.qargs)
    qubit_array = np.array(qubit_indices, dtype=float) if qubit_indices else np.array([0.0])

    family = gate_family(node.name)
    one_hot = np.zeros(len(GATE_FAMILIES), dtype=float)
    one_hot[GATE_TO_IDX[family]] = 1.0

    unitary = gate_unitary_fingerprint(node.op)
    qubit_statistics = np.array(
        [
            float(len(qubit_indices)),
            float(np.mean(qubit_array)),
            float(np.std(qubit_array)),
            float(np.min(qubit_array)),
            float(np.max(qubit_array)),
        ],
        dtype=float,
    )

    return np.concatenate([one_hot, unitary, qubit_statistics])


def build_labeled_interaction_graph(circuit: QuantumCircuit) -> nx.DiGraph:
    dag = circuit_to_dag(circuit)
    graph = nx.DiGraph()
    operation_nodes = list(dag.topological_op_nodes())
    node_map: Dict[Any, int] = {}

    for index, node in enumerate(operation_nodes):
        node_map[node] = index
        qubit_indices = tuple(circuit.find_bit(qubit).index for qubit in node.qargs)
        graph.add_node(
            index,
            name=node.name,
            qargs=qubit_indices,
            features=node_feature_vector(circuit, node),
        )

    for node in operation_nodes:
        source = node_map[node]
        for successor in dag.successors(node):
            if successor in node_map:
                graph.add_edge(source, node_map[successor], edge_type="dag")

    qubit_to_nodes: Dict[int, List[int]] = defaultdict(list)
    for index, node in enumerate(operation_nodes):
        for qubit in node.qargs:
            qubit_to_nodes[circuit.find_bit(qubit).index].append(index)

    for node_indices in qubit_to_nodes.values():
        for source, destination in zip(node_indices, node_indices[1:]):
            if not graph.has_edge(source, destination):
                source_qubits = set(graph.nodes[source]["qargs"])
                destination_qubits = set(graph.nodes[destination]["qargs"])
                graph.add_edge(
                    source,
                    destination,
                    edge_type="shared_qubit",
                    shared_count=len(source_qubits & destination_qubits),
                )

    return graph


def graph_to_adjacency(graph: nx.DiGraph) -> np.ndarray:
    if graph.number_of_nodes() == 0:
        return np.zeros((0, 0), dtype=float)
    return nx.to_numpy_array(graph, nodelist=sorted(graph.nodes()), dtype=float)


def graph_to_feature_matrix(graph: nx.DiGraph) -> np.ndarray:
    if graph.number_of_nodes() == 0:
        return np.zeros((0, FINGERPRINT_DIM), dtype=float)
    return np.vstack([graph.nodes[index]["features"] for index in sorted(graph.nodes())])


def pad_square_matrix(matrix: np.ndarray, target_size: int) -> np.ndarray:
    if matrix.shape[0] == target_size:
        return matrix
    padded = np.zeros((target_size, target_size), dtype=float)
    if matrix.shape[0] > 0:
        padded[: matrix.shape[0], : matrix.shape[1]] = matrix
    return padded


def pad_feature_matrix(matrix: np.ndarray, target_size: int) -> np.ndarray:
    if matrix.shape[0] == target_size:
        return matrix
    padded = np.zeros((target_size, matrix.shape[1]), dtype=float)
    if matrix.shape[0] > 0:
        padded[: matrix.shape[0], :] = matrix
    return padded


def topology_difference(reference_graph: nx.DiGraph, mutant_graph: nx.DiGraph) -> float:
    reference = graph_to_adjacency(reference_graph)
    mutant = graph_to_adjacency(mutant_graph)
    target_size = max(reference.shape[0], mutant.shape[0])
    reference = pad_square_matrix(reference, target_size)
    mutant = pad_square_matrix(mutant, target_size)
    return float(np.sum(np.abs(mutant - reference)) / (np.sum(np.abs(reference)) + 1e-9))


def node_semantic_difference(reference_graph: nx.DiGraph, mutant_graph: nx.DiGraph) -> float:
    reference = graph_to_feature_matrix(reference_graph)
    mutant = graph_to_feature_matrix(mutant_graph)
    target_size = max(reference.shape[0], mutant.shape[0])
    reference = pad_feature_matrix(reference, target_size)
    mutant = pad_feature_matrix(mutant, target_size)
    return float(np.sum(np.abs(mutant - reference)) / (np.sum(np.abs(reference)) + 1e-9))


def order_difference(reference: QuantumCircuit, mutant: QuantumCircuit) -> float:
    reference_sequence = [gate_family(instruction.operation.name) for instruction in reference.data]
    mutant_sequence = [gate_family(instruction.operation.name) for instruction in mutant.data]
    length = max(len(reference_sequence), len(mutant_sequence))
    if length == 0:
        return 0.0

    mismatches = 0
    for index in range(length):
        reference_gate = reference_sequence[index] if index < len(reference_sequence) else "__PAD__"
        mutant_gate = mutant_sequence[index] if index < len(mutant_sequence) else "__PAD__"
        mismatches += int(reference_gate != mutant_gate)
    return mismatches / length


def interaction_difference(reference: QuantumCircuit, mutant: QuantumCircuit) -> float:
    def interaction_multiset(circuit: QuantumCircuit) -> Counter:
        interactions: Counter = Counter()
        for instruction in circuit.data:
            if len(instruction.qubits) == 2:
                family = gate_family(instruction.operation.name)
                qubits = tuple(sorted(circuit.find_bit(qubit).index for qubit in instruction.qubits))
                interactions[(family, qubits)] += 1
        return interactions

    reference_bag = interaction_multiset(reference)
    mutant_bag = interaction_multiset(mutant)
    keys = set(reference_bag) | set(mutant_bag)
    difference = sum(abs(reference_bag[key] - mutant_bag[key]) for key in keys)
    return float(difference / (sum(reference_bag.values()) + 1e-9))


def qubit_usage_difference(reference: QuantumCircuit, mutant: QuantumCircuit) -> float:
    number_of_qubits = max(reference.num_qubits, mutant.num_qubits)

    def usage_vector(circuit: QuantumCircuit) -> np.ndarray:
        vector = np.zeros(number_of_qubits, dtype=float)
        for instruction in circuit.data:
            for qubit in instruction.qubits:
                vector[circuit.find_bit(qubit).index] += 1.0
        return vector / (vector.sum() + 1e-9)

    return float(np.sum(np.abs(usage_vector(reference) - usage_vector(mutant))))


def compute_ciss_with_components(
    reference: QuantumCircuit,
    mutant: QuantumCircuit,
    reference_graph: Optional[nx.DiGraph] = None,
) -> Dict[str, float]:
    """Compute CISS using exactly the IGS-L component formula."""
    start = time.perf_counter()
    graph_reference = reference_graph or build_labeled_interaction_graph(reference)
    graph_mutant = build_labeled_interaction_graph(mutant)

    d_edge = min(1.0, topology_difference(graph_reference, graph_mutant))
    d_node = min(1.0, node_semantic_difference(graph_reference, graph_mutant))
    d_order = min(1.0, order_difference(reference, mutant))
    d_interaction = min(1.0, interaction_difference(reference, mutant))
    d_usage = min(1.0, qubit_usage_difference(reference, mutant))

    delta = (
        W_EDGE * d_edge
        + W_NODE * d_node
        + W_ORDER * d_order
        + W_INTERACTION * d_interaction
        + W_USAGE * d_usage
    )
    score = float(np.clip(1.0 - delta, 0.0, 1.0))
    runtime = time.perf_counter() - start

    return {
        "CISS": round(score, 6),
        "IGSL": round(score, 6),  # Compatibility alias for the existing paper code.
        "CISS_deviation": round(1.0 - score, 6),
        "CISS_edge_diff": round(float(d_edge), 6),
        "CISS_node_diff": round(float(d_node), 6),
        "CISS_order_diff": round(float(d_order), 6),
        "CISS_interaction_diff": round(float(d_interaction), 6),
        "CISS_usage_diff": round(float(d_usage), 6),
        "CISS_time_sec": round(float(runtime), 8),
    }


# MUSKIT PROGRAM SPECIFICATION AND RESULT PARSERS


PAIR_PROBABILITY_PATTERN = re.compile(
    r"^\s*\(\s*(?P<input>\d+)\s*,\s*(?P<output>\d+)\s*\)\s*:\s*"
    r"(?P<probability>[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)\s*$"
)

CLEAN_HEADER_PATTERN = re.compile(r"^(?P<filename>.+?\.py)-{10,}\s*$", re.IGNORECASE)

TEST_RESULT_PATTERN = re.compile(
    r"^\s*file:\s*(?P<name>.+?)\s+with\s+input\s*\[(?P<input>\d+)\]\s*"
    r"(?P<status>"
    r"FAILED\s+DIRECTLY\s+without\s+checking\s+P-Value"
    r"|FAILED\s+WITH\s+P-Value\s+(?P<failed_p>\S+)"
    r"|VALID\s+WITH\s+P-Value\s+(?P<valid_p>\S+)"
    r")\s*$",
    re.IGNORECASE,
)


def parse_program_specification(path: Path) -> Dict[int, Dict[int, float]]:
    specification: Dict[int, Dict[int, float]] = defaultdict(dict)
    with path.open("r", encoding="utf-8-sig", errors="replace") as handle:
        for line_number, line in enumerate(handle, start=1):
            match = PAIR_PROBABILITY_PATTERN.match(line.strip())
            if not match:
                if line.strip():
                    raise ValueError(f"Unrecognized specification line {line_number}: {line[:120]!r}")
                continue
            input_value = int(match.group("input"))
            output_value = int(match.group("output"))
            probability = float(match.group("probability"))
            specification[input_value][output_value] = probability
    return dict(specification)


def compute_distribution_metrics(
    expected: Mapping[int, float], observed: Mapping[int, float]
) -> Optional[Tuple[float, float]]:
    keys = sorted(set(expected) | set(observed))
    if not keys:
        return None
    expected_array = normalize_distribution(np.array([expected.get(key, 0.0) for key in keys]))
    observed_array = normalize_distribution(np.array([observed.get(key, 0.0) for key in keys]))
    if expected_array is None or observed_array is None:
        return None
    jsd = float(jensenshannon(expected_array, observed_array, base=2))
    tvd = float(0.5 * np.sum(np.abs(expected_array - observed_array)))
    return jsd, tvd


def finalize_clean_result_block(
    mutant_name: Optional[str],
    observed_by_input: Mapping[int, Mapping[int, float]],
    specification: Mapping[int, Mapping[int, float]],
) -> Tuple[Optional[Dict[str, Any]], List[Dict[str, Any]]]:
    if mutant_name is None:
        return None, []

    input_rows: List[Dict[str, Any]] = []
    jsd_values: List[float] = []
    tvd_values: List[float] = []

    for input_value in sorted(specification):
        observed = observed_by_input.get(input_value)
        if not observed:
            continue
        metrics = compute_distribution_metrics(specification[input_value], observed)
        if metrics is None:
            continue
        jsd, tvd = metrics
        jsd_values.append(jsd)
        tvd_values.append(tvd)
        input_rows.append(
            {
                "mutant_key": canonical_mutant_name(mutant_name),
                "mutant_name_clean": Path(mutant_name).stem,
                "input": input_value,
                "JSD_published": round(jsd, 8),
                "OIS_published": round(1.0 - jsd, 8),
                "TVD_published": round(tvd, 8),
            }
        )

    summary: Dict[str, Any] = {
        "mutant_key": canonical_mutant_name(mutant_name),
        "clean_result_present": True,
        "spec_input_count": len(specification),
        "ois_input_count": len(jsd_values),
        "ois_missing_spec_inputs": len(specification) - len(jsd_values),
    }

    if jsd_values:
        summary.update(
            {
                "JSD_published_mean": float(np.mean(jsd_values)),
                "JSD_published_median": float(np.median(jsd_values)),
                "JSD_published_max": float(np.max(jsd_values)),
                "OIS_published_mean": 1.0 - float(np.mean(jsd_values)),
                "OIS_published_median": 1.0 - float(np.median(jsd_values)),
                "OIS_published_worst": 1.0 - float(np.max(jsd_values)),
                "TVD_published_mean": float(np.mean(tvd_values)),
                "TVD_published_max": float(np.max(tvd_values)),
            }
        )
    else:
        summary.update(
            {
                "JSD_published_mean": np.nan,
                "JSD_published_median": np.nan,
                "JSD_published_max": np.nan,
                "OIS_published_mean": np.nan,
                "OIS_published_median": np.nan,
                "OIS_published_worst": np.nan,
                "TVD_published_mean": np.nan,
                "TVD_published_max": np.nan,
            }
        )

    return summary, input_rows


def parse_clean_results(
    path: Path,
    specification: Mapping[int, Mapping[int, float]],
) -> Tuple[Dict[str, Dict[str, Any]], List[Dict[str, Any]], List[Dict[str, Any]]]:
    """Stream cleanResults.txt and compute OIS only on specification-covered inputs."""
    summaries: Dict[str, Dict[str, Any]] = {}
    input_rows: List[Dict[str, Any]] = []
    issues: List[Dict[str, Any]] = []

    current_name: Optional[str] = None
    current_observed: Dict[int, Dict[int, float]] = defaultdict(dict)

    def flush() -> None:
        nonlocal current_name, current_observed
        summary, rows = finalize_clean_result_block(current_name, current_observed, specification)
        if summary is not None:
            summaries[summary["mutant_key"]] = summary
            input_rows.extend(rows)
        current_name = None
        current_observed = defaultdict(dict)

    with path.open("r", encoding="utf-8-sig", errors="replace") as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line:
                continue

            header = CLEAN_HEADER_PATTERN.match(line)
            if header:
                flush()
                current_name = header.group("filename")
                continue

            pair = PAIR_PROBABILITY_PATTERN.match(line)
            if pair and current_name is not None:
                input_value = int(pair.group("input"))
                if input_value not in specification:
                    # Preserve the published data, but do not compare an input
                    # for which the program specification has no distribution.
                    continue
                output_value = int(pair.group("output"))
                probability = float(pair.group("probability"))
                current_observed[input_value][output_value] = probability
                continue

            issues.append(
                {
                    "source": str(path),
                    "line": line_number,
                    "reason": "unparsed_clean_result_line",
                    "text": line[:240],
                }
            )

    flush()
    return summaries, input_rows, issues


def aggregate_oracle_records(
    records: Sequence[Dict[str, Any]],
    specification_inputs: set[int],
) -> Dict[str, Any]:
    def aggregate(selected: Sequence[Dict[str, Any]], suffix: str) -> Dict[str, Any]:
        direct = sum(record["status"] == "direct_failure" for record in selected)
        probability = sum(record["status"] == "probability_failure" for record in selected)
        valid = sum(record["status"] == "valid" for record in selected)
        count = len(selected)
        p_values = [record["p_value"] for record in selected if record["p_value"] is not None]
        return {
            f"oracle_test_count{suffix}": count,
            f"wrong_output_count{suffix}": direct,
            f"probability_failure_count{suffix}": probability,
            f"valid_count{suffix}": valid,
            f"wrong_output_rate{suffix}": direct / count if count else np.nan,
            f"probability_failure_rate{suffix}": probability / count if count else np.nan,
            f"oracle_impact_rate{suffix}": (direct + probability) / count if count else np.nan,
            f"oracle_survival_rate{suffix}": valid / count if count else np.nan,
            f"p_value_median{suffix}": float(np.median(p_values)) if p_values else np.nan,
        }

    all_records = list(records)
    covered_records = [record for record in records if record["input"] in specification_inputs]
    out_of_specification = [record for record in records if record["input"] not in specification_inputs]

    result = aggregate(all_records, "_all")
    result.update(aggregate(covered_records, "_spec"))
    result["out_of_specification_test_count"] = len(out_of_specification)
    result["oracle_killed_at_least_once_all"] = bool(
        result["wrong_output_count_all"] + result["probability_failure_count_all"] > 0
    )
    result["oracle_killed_at_least_once_spec"] = bool(
        result["wrong_output_count_spec"] + result["probability_failure_count_spec"] > 0
    )
    return result


def parse_test_results(
    path: Path,
    specification_inputs: set[int],
) -> Tuple[Dict[str, Dict[str, Any]], List[Dict[str, Any]]]:
    records_by_mutant: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    issues: List[Dict[str, Any]] = []

    with path.open("r", encoding="utf-8-sig", errors="replace") as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line:
                continue
            match = TEST_RESULT_PATTERN.match(line)
            if not match:
                issues.append(
                    {
                        "source": str(path),
                        "line": line_number,
                        "reason": "unparsed_test_result_line",
                        "text": line[:240],
                    }
                )
                continue

            status_text = match.group("status").lower()
            if status_text.startswith("failed directly"):
                status = "direct_failure"
                p_value = None
            elif status_text.startswith("failed with"):
                status = "probability_failure"
                p_value = safe_float(match.group("failed_p"))
            else:
                status = "valid"
                p_value = safe_float(match.group("valid_p"))

            key = canonical_mutant_name(match.group("name"))
            records_by_mutant[key].append(
                {
                    "input": int(match.group("input")),
                    "status": status,
                    "p_value": p_value,
                }
            )

    summaries = {
        key: aggregate_oracle_records(records, specification_inputs)
        for key, records in records_by_mutant.items()
    }
    return summaries, issues


# MUTATION METADATA AND CIRCUIT DIFFERENCING


ADD_PATTERN = re.compile(
    r"^(?P<id>\d+)?AddGate_(?P<gate>[A-Za-z0-9]+)_inGap_(?P<position>\d+)_?$",
    re.IGNORECASE,
)
REMOVE_PATTERN = re.compile(r"^RemoveGate_(?P<position>\d+)_?$", re.IGNORECASE)
LITTLE_ADD_PATTERN = re.compile(r"^Add(?P<id>\d+)$", re.IGNORECASE)
LITTLE_REMOVE_PATTERN = re.compile(r"^Remove(?P<id>\d+)$", re.IGNORECASE)
LITTLE_REPLACE_PATTERN = re.compile(r"^Replace(?P<id>\d+)$", re.IGNORECASE)
REPLACE_PATTERN = re.compile(r"^(?P<id>\d+)?ReplaceGate$", re.IGNORECASE)


def parse_filename_metadata(stem: str) -> Dict[str, Any]:
    match = ADD_PATTERN.match(stem)
    if match:
        return {
            "mutation_operator": "Add",
            "mutant_id": int(match.group("id")) if match.group("id") else np.nan,
            "filename_mutated_gate": match.group("gate").lower(),
            "filename_position": int(match.group("position")),
        }

    match = REMOVE_PATTERN.match(stem)
    if match:
        return {
            "mutation_operator": "Remove",
            "mutant_id": np.nan,
            "filename_mutated_gate": None,
            "filename_position": int(match.group("position")),
        }

    match = REPLACE_PATTERN.match(stem)
    if match:
        return {
            "mutation_operator": "Replace",
            "mutant_id": int(match.group("id")) if match.group("id") else np.nan,
            "filename_mutated_gate": None,
            "filename_position": np.nan,
        }

    for pattern, operator in (
        (LITTLE_ADD_PATTERN, "Add"),
        (LITTLE_REMOVE_PATTERN, "Remove"),
        (LITTLE_REPLACE_PATTERN, "Replace"),
    ):
        match = pattern.match(stem)
        if match:
            return {
                "mutation_operator": operator,
                "mutant_id": int(match.group("id")),
                "filename_mutated_gate": None,
                "filename_position": np.nan,
            }

    return {
        "mutation_operator": "Unknown",
        "mutant_id": np.nan,
        "filename_mutated_gate": None,
        "filename_position": np.nan,
    }


def instruction_descriptor(circuit: QuantumCircuit, instruction: Any) -> Dict[str, Any]:
    qubits = tuple(circuit.find_bit(qubit).index for qubit in instruction.qubits)
    parameters: List[str] = []
    for parameter in instruction.operation.params:
        try:
            parameters.append(f"{float(parameter):.12g}")
        except Exception:
            parameters.append(str(parameter))
    return {
        "name": instruction.operation.name.lower(),
        "qubits": qubits,
        "parameters": tuple(parameters),
    }


def descriptor_token(descriptor: Mapping[str, Any]) -> str:
    return f"{descriptor['name']}|{descriptor['qubits']}|{descriptor['parameters']}"


def infer_mutation_difference(reference: QuantumCircuit, mutant: QuantumCircuit) -> Dict[str, Any]:
    reference_descriptors = [instruction_descriptor(reference, instruction) for instruction in reference.data]
    mutant_descriptors = [instruction_descriptor(mutant, instruction) for instruction in mutant.data]
    reference_tokens = [descriptor_token(descriptor) for descriptor in reference_descriptors]
    mutant_tokens = [descriptor_token(descriptor) for descriptor in mutant_descriptors]

    matcher = difflib.SequenceMatcher(a=reference_tokens, b=mutant_tokens, autojunk=False)
    inserted: List[Dict[str, Any]] = []
    deleted: List[Dict[str, Any]] = []
    replacements: List[Tuple[Dict[str, Any], Dict[str, Any], int]] = []
    first_position: Optional[int] = None

    for tag, i1, i2, j1, j2 in matcher.get_opcodes():
        if tag == "equal":
            continue
        if first_position is None:
            first_position = min(i1, j1) + 1  # One-based position for reporting.

        if tag == "insert":
            inserted.extend(mutant_descriptors[j1:j2])
        elif tag == "delete":
            deleted.extend(reference_descriptors[i1:i2])
        elif tag == "replace":
            reference_segment = reference_descriptors[i1:i2]
            mutant_segment = mutant_descriptors[j1:j2]
            paired = min(len(reference_segment), len(mutant_segment))
            for offset in range(paired):
                replacements.append((reference_segment[offset], mutant_segment[offset], i1 + offset + 1))
            if len(reference_segment) > paired:
                deleted.extend(reference_segment[paired:])
            if len(mutant_segment) > paired:
                inserted.extend(mutant_segment[paired:])

    added_gates = ";".join(item["name"] for item in inserted) or None
    removed_gates = ";".join(item["name"] for item in deleted) or None
    replacement_pairs = (
        ";".join(f"{old['name']}->{new['name']}@{position}" for old, new, position in replacements)
        or None
    )

    return {
        "inferred_position": first_position if first_position is not None else np.nan,
        "inferred_added_gate": added_gates,
        "inferred_removed_gate": removed_gates,
        "inferred_replacement": replacement_pairs,
        "inferred_insert_count": len(inserted),
        "inferred_delete_count": len(deleted),
        "inferred_replace_count": len(replacements),
        "reference_gate_count": len(reference.data),
        "mutant_gate_count": len(mutant.data),
        "gate_count_change": len(mutant.data) - len(reference.data),
    }


# RESULT CLASSIFICATION AND ANALYSIS


def classify_visibility(row: Mapping[str, Any]) -> str:
    sis_value = row.get("SIS")
    ciss_value = row.get("CISS")
    ois_value = row.get("OIS_published_mean")

    if pd.isna(ois_value):
        return "insufficient_behavioral_data"

    sis_detected = pd.notna(sis_value) and float(sis_value) < SIS_THRESHOLD
    ciss_detected = pd.notna(ciss_value) and float(ciss_value) < CISS_THRESHOLD
    ois_detected = float(ois_value) < OIS_THRESHOLD

    if sis_detected and ciss_detected and ois_detected:
        return "multi_view_visible"
    if (not sis_detected) and ciss_detected and ois_detected:
        return "structurally_hidden"
    if (not sis_detected) and (not ciss_detected) and ois_detected:
        return "pre_execution_hidden"
    if (sis_detected or ciss_detected) and not ois_detected:
        return "representation_only_or_low_behavioral_response"
    if sis_detected and not ciss_detected:
        return "sis_only_response"
    if (not sis_detected) and ciss_detected:
        return "ciss_only_response"
    return "low_response"


def build_group_summary(data: pd.DataFrame) -> pd.DataFrame:
    if data.empty:
        return pd.DataFrame()

    group_columns = ["program", "mutation_operator"]
    summary = (
        data.groupby(group_columns, dropna=False)
        .agg(
            n=("mutant_key", "size"),
            mean_SIS=("SIS", "mean"),
            median_SIS=("SIS", "median"),
            mean_CISS=("CISS", "mean"),
            median_CISS=("CISS", "median"),
            mean_OIS_published=("OIS_published_mean", "mean"),
            median_OIS_published=("OIS_published_mean", "median"),
            mean_oracle_impact_spec=("oracle_impact_rate_spec", "mean"),
            median_oracle_impact_spec=("oracle_impact_rate_spec", "median"),
            mean_wrong_output_rate_spec=("wrong_output_rate_spec", "mean"),
            mean_probability_failure_rate_spec=("probability_failure_rate_spec", "mean"),
            mean_SIS_time_sec=("SIS_time_sec", "mean"),
            mean_CISS_time_sec=("CISS_time_sec", "mean"),
            missing_published_OIS=("OIS_published_mean", lambda series: int(series.isna().sum())),
            missing_oracle=("oracle_impact_rate_spec", lambda series: int(series.isna().sum())),
        )
        .reset_index()
    )
    return summary


def safe_spearman(x: pd.Series, y: pd.Series) -> Tuple[int, float, float]:
    pair = pd.DataFrame({"x": x, "y": y}).dropna()
    if len(pair) < 3 or pair["x"].nunique() < 2 or pair["y"].nunique() < 2:
        return len(pair), np.nan, np.nan
    result = spearmanr(pair["x"], pair["y"])
    return len(pair), float(result.statistic), float(result.pvalue)


def build_correlation_table(data: pd.DataFrame) -> pd.DataFrame:
    targets = {
        "oracle_impact_rate_spec": "Muskit overall oracle impact",
        "wrong_output_rate_spec": "Muskit wrong-output rate",
        "probability_failure_rate_spec": "Muskit probability-failure rate",
        "JSD_published_mean": "Published-distribution behavioral deviation",
    }
    metrics = {
        "SIS_deviation": "SIS deviation",
        "CISS_deviation": "CISS deviation",
        "JSD_published_mean": "OIS/JSD behavioral deviation",
    }

    rows: List[Dict[str, Any]] = []
    group_definitions: List[Tuple[str, str, pd.DataFrame]] = [("all", "all", data)]
    for program, group in data.groupby("program"):
        group_definitions.append(("program", str(program), group))
    for operator, group in data.groupby("mutation_operator"):
        group_definitions.append(("operator", str(operator), group))

    for group_type, group_name, group in group_definitions:
        for metric_column, metric_label in metrics.items():
            for target_column, target_label in targets.items():
                if metric_column == target_column:
                    continue
                n, rho, p_value = safe_spearman(group[metric_column], group[target_column])
                rows.append(
                    {
                        "group_type": group_type,
                        "group": group_name,
                        "metric": metric_label,
                        "target": target_label,
                        "n": n,
                        "spearman_rho": rho,
                        "p_value": p_value,
                    }
                )
    return pd.DataFrame(rows)


# PIPELINE


def validate_subject_paths(dataset_root: Path, subject: SubjectConfig) -> Dict[str, Path]:
    folder = dataset_root / subject.program
    paths = {
        "folder": folder,
        "original": folder / subject.original_file,
        "mutants": folder / subject.mutant_directory,
        "specification": folder / subject.specification_file,
        "clean_results": folder / subject.clean_results_file,
        "test_results": folder / subject.test_results_file,
    }
    missing = [name for name, path in paths.items() if name != "folder" and not path.exists()]
    if missing:
        details = ", ".join(f"{name}={paths[name]}" for name in missing)
        raise FileNotFoundError(f"Missing required {subject.program} paths: {details}")
    return paths


def process_subject_external_results(
    subject: SubjectConfig,
    paths: Mapping[str, Path],
) -> Tuple[
    Dict[int, Dict[int, float]],
    Dict[str, Dict[str, Any]],
    Dict[str, Dict[str, Any]],
    List[Dict[str, Any]],
    List[Dict[str, Any]],
]:
    specification = parse_program_specification(paths["specification"])
    clean_summaries, input_rows, clean_issues = parse_clean_results(
        paths["clean_results"], specification
    )
    oracle_summaries, test_issues = parse_test_results(
        paths["test_results"], set(specification)
    )

    for row in input_rows:
        row["program"] = subject.program

    issues = clean_issues + test_issues
    for issue in issues:
        issue["program"] = subject.program

    return specification, clean_summaries, oracle_summaries, input_rows, issues


def run_pipeline(args: argparse.Namespace) -> int:
    dataset_root = Path(args.dataset_root)
    output_directory = Path(args.output_dir)
    ensure_output_directory(output_directory)

    selected_programs = {program.strip().lower() for program in args.program} if args.program else None
    subjects = [
        subject for subject in SUBJECTS
        if selected_programs is None or subject.program.lower() in selected_programs
    ]
    if not subjects:
        raise ValueError("No valid programs selected. Use CE, IQFT, LittleBV, or QRAM.")

    all_rows: List[Dict[str, Any]] = []
    all_input_rows: List[Dict[str, Any]] = []
    exclusions: List[Dict[str, Any]] = []
    audit_rows: List[Dict[str, Any]] = []

    for subject in subjects:
        print(f"\n{'=' * 78}\nProcessing {subject.program}\n{'=' * 78}")
        paths = validate_subject_paths(dataset_root, subject)
        (
            specification,
            clean_summaries,
            oracle_summaries,
            input_rows,
            parser_issues,
        ) = process_subject_external_results(subject, paths)
        all_input_rows.extend(input_rows)
        exclusions.extend(parser_issues)

        mutant_files = sorted(paths["mutants"].glob("*.py"), key=lambda path: path.name.lower())
        if args.limit is not None:
            mutant_files = mutant_files[: args.limit]

        audit_rows.append(
            {
                "program": subject.program,
                "reference_file": str(paths["original"]),
                "mutant_directory": str(paths["mutants"]),
                "mutant_file_count_processed": len(mutant_files),
                "specification_input_count": len(specification),
                "clean_result_mutant_count": len(clean_summaries),
                "oracle_result_mutant_count": len(oracle_summaries),
                "input_level_ois_row_count": sum(row["program"] == subject.program for row in all_input_rows),
            }
        )

        if args.parse_only:
            continue

        try:
            reference = load_circuit_from_python(paths["original"])
            reference_graph = build_labeled_interaction_graph(reference)
        except Exception as exc:
            exclusions.append(
                {
                    "program": subject.program,
                    "mutant": None,
                    "source": str(paths["original"]),
                    "reason": "reference_load_failure",
                    "text": serialize_error(exc),
                }
            )
            print(f"[ERROR] Could not load {subject.program} reference: {exc}")
            continue

        iterator = tqdm(mutant_files, desc=f"{subject.program} mutants", unit="mutant")
        for mutant_path in iterator:
            stem = mutant_path.stem
            key = canonical_mutant_name(stem)
            filename_metadata = parse_filename_metadata(stem)

            base_row: Dict[str, Any] = {
                "program": subject.program,
                "mutant_name": stem,
                "mutant_key": key,
                "mutant_path": str(mutant_path),
                "reference_qubits": reference.num_qubits,
                "reference_depth": reference.depth(),
                **filename_metadata,
            }

            try:
                mutant = load_circuit_from_python(mutant_path)
                inferred = infer_mutation_difference(reference, mutant)
                sis = compute_sis_with_components(reference, mutant)
                ciss = compute_ciss_with_components(reference, mutant, reference_graph)
            except Exception as exc:
                exclusions.append(
                    {
                        "program": subject.program,
                        "mutant": stem,
                        "source": str(mutant_path),
                        "reason": "circuit_or_metric_failure",
                        "text": serialize_error(exc),
                    }
                )
                continue

            row = {**base_row, **inferred, **sis, **ciss}
            row.update(clean_summaries.get(key, {}))
            row.update(oracle_summaries.get(key, {}))
            row["clean_result_present"] = key in clean_summaries
            row["oracle_result_present"] = key in oracle_summaries
            row["SIS_detected_095"] = row["SIS"] < SIS_THRESHOLD
            row["CISS_detected_095"] = row["CISS"] < CISS_THRESHOLD
            ois_mean = row.get("OIS_published_mean", np.nan)
            row["OIS_detected_095"] = bool(pd.notna(ois_mean) and float(ois_mean) < OIS_THRESHOLD)
            row["visibility_class_095"] = classify_visibility(row)
            all_rows.append(row)

            if args.checkpoint_every > 0 and len(all_rows) % args.checkpoint_every == 0:
                pd.DataFrame(all_rows).to_csv(
                    output_directory / "muskit_metric_comparison_checkpoint.csv", index=False
                )

    pd.DataFrame(all_input_rows).to_csv(
        output_directory / "muskit_input_level_ois.csv", index=False
    )
    pd.DataFrame(exclusions).to_csv(
        output_directory / "muskit_exclusions.csv", index=False
    )
    pd.DataFrame(audit_rows).to_csv(
        output_directory / "muskit_dataset_audit.csv", index=False
    )

    if args.parse_only:
        print("\nParse-only mode complete.")
        print(f"Outputs: {output_directory}")
        return 0

    comparison = pd.DataFrame(all_rows)
    comparison_path = output_directory / "muskit_metric_comparison.csv"
    comparison.to_csv(comparison_path, index=False)

    if not comparison.empty:
        build_group_summary(comparison).to_csv(
            output_directory / "muskit_summary_by_program_operator.csv", index=False
        )
        build_correlation_table(comparison).to_csv(
            output_directory / "muskit_spearman_correlations.csv", index=False
        )
        (
            comparison.groupby(["program", "mutation_operator", "visibility_class_095"])
            .size()
            .reset_index(name="n")
            .to_csv(output_directory / "muskit_visibility_class_counts.csv", index=False)
        )

    checkpoint = output_directory / "muskit_metric_comparison_checkpoint.csv"
    if checkpoint.exists():
        checkpoint.unlink()

    print("\n" + "=" * 78)
    print("MUSKIT COMPARISON COMPLETE")
    print("=" * 78)
    print(f"Successful mutant rows: {len(comparison)}")
    print(f"Input-level OIS rows:   {len(all_input_rows)}")
    print(f"Logged exclusions:      {len(exclusions)}")
    print(f"Main output:             {comparison_path}")
    print("\nUse columns ending in '_spec' for the primary Muskit comparison.")
    print("CISS is a neutral display name; the calculation is unchanged IGS-L.")
    return 0


def parse_arguments(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Compute SIS and CISS on Muskit mutants and compare them with Muskit oracle outcomes."
    )
    parser.add_argument(
        "--dataset-root",
        default=str(DEFAULT_DATASET_ROOT),
        help="Path to the Muskit 'Experimental Data' directory.",
    )
    parser.add_argument(
        "--output-dir",
        default=str(DEFAULT_OUTPUT_DIR),
        help="Directory for CSV outputs.",
    )
    parser.add_argument(
        "--program",
        action="append",
        help="Process one program only. Repeat for multiple programs, e.g. --program CE --program IQFT.",
    )
    parser.add_argument(
        "--limit",
        type=int,
        default=None,
        help="Pilot mode: process only the first N mutant files per selected program.",
    )
    parser.add_argument(
        "--checkpoint-every",
        type=int,
        default=50,
        help="Write a temporary checkpoint after this many successful mutant rows. Use 0 to disable.",
    )
    parser.add_argument(
        "--parse-only",
        action="store_true",
        help="Parse Muskit specifications/results without loading circuits or requiring Qiskit.",
    )
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_arguments(argv)
    if not args.parse_only and not QISKIT_AVAILABLE:
        print(
            "[ERROR] Qiskit is required for SIS/CISS computation.\n"
            "Install dependencies with:\n"
            "  python -m pip install qiskit numpy pandas scipy networkx tqdm",
            file=sys.stderr,
        )
        return 2

    try:
        return run_pipeline(args)
    except KeyboardInterrupt:
        print("\nInterrupted by user. A checkpoint may be available in the output directory.")
        return 130
    except Exception as exc:
        print(f"[FATAL] {serialize_error(exc, maximum=1000)}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())

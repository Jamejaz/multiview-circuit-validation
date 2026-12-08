"""Mutation generator, metric corpus and baselines for SIS, CISS (IGS-L) and OIS.

Generates the mutants (seed 42, severities 0.1, 0.3, 0.6) for the QASMBench
references and computes SIS, CISS, OIS and the baselines GSS, EJS and GES.
Additional analyses:

1. Shot noise. Mutants whose OIS lies within SHOT_NOISE_BAND of 0.95 are
   re-simulated SHOT_NOISE_REPEATS times at 1,024 shots and once at 8,192 shots,
   and decision flips are recorded.
2. Pearson r and R^2 against continuous OIS, for the CISS ablation and the
   baselines.
3. The same ablation and baseline tables per mutation operator.
4. Parameterized circuits (file names containing qaoa, vqe, ansatz, variational
   or vqc) are tagged and summarized separately.

Usage: python mutation_pipeline.py
Outputs (in OUTPUT_DIR): full_metric_corpus.csv, shot_noise_robustness.csv,
table_ablation_pooled.csv, table_baseline_pooled.csv,
table_ablation_by_operator.csv, table_baseline_by_operator.csv,
table_parameterized_vs_core.csv
"""

import os
import random
import warnings
from collections import Counter, defaultdict

import numpy as np
import pandas as pd
from tqdm import tqdm
import networkx as nx

from scipy.stats import pearsonr, spearmanr
from scipy.spatial.distance import jensenshannon

warnings.filterwarnings("ignore")

from qiskit import QuantumCircuit, transpile
from qiskit_aer import Aer
from qiskit.converters import circuit_to_dag
from qiskit.quantum_info import Operator
from qiskit.circuit.library import XGate, HGate, SGate, TGate
from qiskit.circuit import CircuitInstruction

BACKEND = Aer.get_backend("aer_simulator")

# CONFIG
ROOT_FOLDER = r"data/QASMBench"
OUTPUT_DIR = r"results"
os.makedirs(OUTPUT_DIR, exist_ok=True)

MAX_QUBITS_STRUCT = 40
MAX_GATES = 2000
MAX_QUBITS_OIS = 14
SHOTS = 1024
SEVERITY_LEVELS = [0.1, 0.3, 0.6]
RANDOM_SEED = 42
DETECTION_THRESHOLD = 0.95

# analysis 1 config
SHOT_NOISE_BAND = 0.05      # flag instances with |OIS - 0.95| <= this
SHOT_NOISE_REPEATS = 5      # fresh 1024-shot resimulations per flagged instance
HIGH_SHOTS = 8192           # higher-fidelity comparison run

# analysis 4 config
PARAM_KEYWORDS = ["qaoa", "vqe", "ansatz", "variational", "vqc"]

random.seed(RANDOM_SEED)
np.random.seed(RANDOM_SEED)

ANOMALY_TYPES = [
    "gate_deletion_1q", "gate_deletion_2q", "gate_insertion",
    "gate_substitution", "gate_reorder", "trojan_NOT", "trojan_H", "qubit_swap",
]

GATE_FAMILIES = [
    "h", "x", "y", "z", "s", "sdg", "t", "tdg",
    "rx", "ry", "rz", "sx",
    "cx", "cz", "swap", "ccx",
    "measure", "reset", "other"
]
GATE_TO_IDX = {g: i for i, g in enumerate(GATE_FAMILIES)}

MAIN_WEIGHTS = dict(edge=0.15, node=0.35, order=0.20, inter=0.20, usage=0.10)
EQUAL_WEIGHTS = dict(edge=0.2, node=0.2, order=0.2, inter=0.2, usage=0.2)
_no_usage_raw = dict(edge=0.15, node=0.35, order=0.20, inter=0.20, usage=0.0)
_s = sum(_no_usage_raw.values())
NO_USAGE_WEIGHTS = {k: v / _s for k, v in _no_usage_raw.items()}
TOPOLOGY_ONLY_WEIGHTS = dict(edge=1.0, node=0.0, order=0.0, inter=0.0, usage=0.0)

_UNITARY_CACHE = {}


# CIRCUIT LOADING  (adds corpus_tag for analysis 4)
def infer_size_category(n_qubits):
    if n_qubits <= 5:
        return "small"
    elif n_qubits <= 15:
        return "medium"
    return "large"


def is_parameterized_circuit(path_or_name):
    n = path_or_name.lower()
    return any(k in n for k in PARAM_KEYWORDS)


def load_filtered_circuits(root_folder):
    if not os.path.exists(root_folder):
        raise FileNotFoundError(f"ROOT_FOLDER does not exist: {root_folder}")

    qasm_paths = []
    for r, _, files in os.walk(root_folder):
        for f in files:
            if f.lower().endswith(".qasm"):
                qasm_paths.append(os.path.join(r, f))

    print(f"Found {len(qasm_paths)} .qasm files under: {root_folder}")

    circuits = []
    skipped = []
    for path in qasm_paths:
        fname = os.path.basename(path)
        try:
            qc = QuantumCircuit.from_qasm_file(path)
        except Exception as e:
            skipped.append((fname, f"parse_error: {e}"))
            continue
        if qc.num_qubits > MAX_QUBITS_STRUCT:
            skipped.append((fname, f"too_many_qubits({qc.num_qubits})"))
            continue
        if len(qc.data) > MAX_GATES:
            skipped.append((fname, f"too_many_gates({len(qc.data)})"))
            continue
        size_cat = infer_size_category(qc.num_qubits)
        corpus_tag = "parameterized" if is_parameterized_circuit(path) else "core"
        circuits.append((fname, qc, size_cat, corpus_tag))

    n_param = sum(1 for c in circuits if c[3] == "parameterized")
    print(f"Loaded {len(circuits)} circuits after filtering "
          f"({n_param} tagged 'parameterized', {len(circuits)-n_param} tagged 'core')")
    if n_param < 10:
        print("  WARNING: fewer than 10 parameterized circuits found. Treat analysis 4 "
              "results as a preliminary signal only, and say so explicitly in the paper.")
    if skipped:
        pd.DataFrame(skipped, columns=["name", "reason"]).to_csv(
            os.path.join(OUTPUT_DIR, "skipped_circuits_log.csv"), index=False)
        print(f"  -> {len(skipped)} files skipped; see skipped_circuits_log.csv")
    return circuits


# ANOMALY INJECTION (unchanged from the original pipeline)
def inject_severity(qc, anomaly, severity):
    q = qc.copy()
    total = len(q.data)
    cap = max(1, total // 2)

    if anomaly == "gate_deletion_1q":
        elig = [i for i, inst in enumerate(q.data) if inst.operation.num_qubits == 1]
        if not elig:
            return q
        k = max(1, min(int(np.ceil(severity * len(elig))), len(elig), cap))
        rm = set(random.sample(elig, k))
        q.data = [inst for i, inst in enumerate(q.data) if i not in rm]

    elif anomaly == "gate_deletion_2q":
        elig = [i for i, inst in enumerate(q.data) if inst.operation.num_qubits == 2]
        if not elig:
            return q
        k = max(1, min(int(np.ceil(severity * len(elig))), len(elig), cap))
        rm = set(random.sample(elig, k))
        q.data = [inst for i, inst in enumerate(q.data) if i not in rm]

    elif anomaly == "gate_insertion":
        insert_gates = [HGate(), XGate(), SGate()]
        k = max(1, min(int(np.ceil(severity * total)), cap))
        for _ in range(k):
            pos = random.randint(0, len(q.data))
            qb = random.randint(0, q.num_qubits - 1)
            gate = random.choice(insert_gates)
            q.data.insert(pos, CircuitInstruction(gate, qubits=[q.qubits[qb]]))

    elif anomaly == "gate_substitution":
        substitute_map = {
            "h": XGate(), "x": HGate(), "s": TGate(), "t": SGate(),
            "z": XGate(), "y": HGate(), "sx": HGate(),
            "rx": HGate(), "ry": XGate(), "rz": SGate(),
        }
        elig = [i for i, inst in enumerate(q.data)
                if inst.operation.num_qubits == 1 and inst.operation.name.lower() in substitute_map]
        if not elig:
            return q
        k = max(1, min(int(np.ceil(severity * len(elig))), len(elig)))
        for i in random.sample(elig, k):
            op_name = q.data[i].operation.name.lower()
            q.data[i] = CircuitInstruction(substitute_map.get(op_name, HGate()), qubits=q.data[i].qubits)

    elif anomaly == "gate_reorder":
        d = list(q.data)
        n_swap = max(1, int(np.ceil(severity * len(d))))
        for _ in range(n_swap):
            if len(d) >= 2:
                i, j = random.sample(range(len(d)), 2)
                d[i], d[j] = d[j], d[i]
        q.data = d

    elif anomaly in ["trojan_NOT", "trojan_H"]:
        k = max(1, min(int(np.ceil(severity * total)), cap))
        gate = XGate() if anomaly == "trojan_NOT" else HGate()
        for _ in range(k):
            qb = random.randint(0, q.num_qubits - 1)
            pos = random.randint(0, len(q.data))
            q.data.insert(pos, CircuitInstruction(gate, qubits=[q.qubits[qb]]))

    elif anomaly == "qubit_swap":
        k = max(1, min(int(np.ceil(severity * total)), cap))
        if q.num_qubits >= 2:
            for _ in range(k):
                a, b = random.sample(range(q.num_qubits), 2)
                q.swap(a, b)

    return q


# SIS + baselines GSD / EJS / GES (unchanged)
def _dag_feature_vector(qc):
    dag = circuit_to_dag(qc)
    nodes = list(dag.topological_op_nodes())
    indeg = np.array([len(list(dag.predecessors(n))) for n in nodes]) if nodes else np.array([0])
    outdeg = np.array([len(list(dag.successors(n))) for n in nodes]) if nodes else np.array([0])
    gc = len(qc.data)
    cx = qc.count_ops().get("cx", 0)
    return np.array([
        float(len(nodes)), float(gc), float(qc.depth()), float(cx),
        float(cx) / max(gc, 1), float(np.mean(indeg)), float(np.mean(outdeg)),
        float(np.max(indeg)), float(np.max(outdeg)),
    ])


def compute_sis(ref, test):
    def nd(a, b):
        return abs(a - b) / max(b, 1)
    d_gate = nd(len(test.data), len(ref.data))
    d_depth = nd(test.depth(), ref.depth())
    d_cx = nd(test.count_ops().get("cx", 0), ref.count_ops().get("cx", 0))
    v_ref, v_tst = _dag_feature_vector(ref), _dag_feature_vector(test)
    d_topo = float(np.sum(np.abs(v_tst - v_ref)) / (np.sum(np.abs(v_ref)) + 1e-9))
    sis = 1.0 - 0.25 * (d_gate + d_depth + d_cx + d_topo)
    return round(float(max(0.0, min(1.0, sis))), 6)


def compute_global_structural_distance(ref, test):
    def nd(a, b):
        return abs(a - b) / max(b, 1)
    d_gate = nd(len(test.data), len(ref.data))
    d_depth = nd(test.depth(), ref.depth())
    d_cx = nd(test.count_ops().get("cx", 0), ref.count_ops().get("cx", 0))
    gsd = 1.0 - (d_gate + d_depth + d_cx) / 3.0
    return round(float(max(0.0, min(1.0, gsd))), 6)


def _two_qubit_edge_set(qc):
    edges = set()
    for inst in qc.data:
        if len(inst.qubits) == 2:
            qids = tuple(sorted(qc.find_bit(q).index for q in inst.qubits))
            edges.add(qids)
    return edges


def compute_edge_jaccard_similarity(ref, test):
    e_ref = _two_qubit_edge_set(ref)
    e_tst = _two_qubit_edge_set(test)
    if not e_ref and not e_tst:
        return 1.0
    inter = len(e_ref & e_tst)
    union = len(e_ref | e_tst)
    jaccard = inter / union if union > 0 else 1.0
    return round(float(jaccard), 6)


def gate_family(name):
    n = name.lower()
    return n if n in GATE_TO_IDX else "other"


def _levenshtein(seq_a, seq_b):
    n, m = len(seq_a), len(seq_b)
    if n == 0:
        return m
    if m == 0:
        return n
    prev = np.arange(m + 1, dtype=np.int32)
    curr = np.zeros(m + 1, dtype=np.int32)
    for i in range(1, n + 1):
        curr[0] = i
        ai = seq_a[i - 1]
        for j in range(1, m + 1):
            cost = 0 if ai == seq_b[j - 1] else 1
            curr[j] = min(prev[j] + 1, curr[j - 1] + 1, prev[j - 1] + cost)
        prev, curr = curr, prev
    return int(prev[m])


def compute_gate_sequence_edit_similarity(ref, test):
    seq_r = [gate_family(inst.operation.name) for inst in ref.data]
    seq_t = [gate_family(inst.operation.name) for inst in test.data]
    max_len = max(len(seq_r), len(seq_t), 1)
    dist = _levenshtein(seq_r, seq_t)
    sim = 1.0 - dist / max_len
    return round(float(max(0.0, min(1.0, sim))), 6)


# IGS-L (unchanged)
def _gate_unitary_fingerprint(gate):
    try:
        key = (gate.name, tuple(float(p) for p in gate.params))
    except Exception:
        key = (gate.name,)
    if key in _UNITARY_CACHE:
        return _UNITARY_CACHE[key]
    try:
        U = Operator(gate).data
        n = U.shape[0]
        re, im = U.real, U.imag
        fp = np.array([
            float(np.trace(re)), float(np.linalg.norm(U - np.eye(n))),
            float(np.sum(np.abs(im))), float(np.max(np.abs(re))),
            float(np.max(np.abs(im))), float(np.sum(np.abs(re - np.diag(np.diag(re))))),
        ])
    except Exception:
        fp = np.zeros(6)
    _UNITARY_CACHE[key] = fp
    return fp


def node_feature_vector(qc, node, use_unitary=True):
    qids = tuple(qc.find_bit(q).index for q in node.qargs)
    qarr = np.array(qids, dtype=float) if len(qids) > 0 else np.array([0.0])
    fam = gate_family(node.name)
    one_hot = np.zeros(len(GATE_FAMILIES))
    one_hot[GATE_TO_IDX[fam]] = 1.0
    qubit_stats = np.array([
        float(len(qids)), float(np.mean(qarr)), float(np.std(qarr)),
        float(np.min(qarr)), float(np.max(qarr)),
    ])
    if use_unitary:
        unitary_fp = _gate_unitary_fingerprint(node.op)
        return np.concatenate([one_hot, unitary_fp, qubit_stats])
    return np.concatenate([one_hot, qubit_stats])


def build_labeled_interaction_graph(qc, use_unitary=True):
    dag = circuit_to_dag(qc)
    G = nx.DiGraph()
    op_nodes = list(dag.topological_op_nodes())
    node_map = {}
    for idx, node in enumerate(op_nodes):
        node_map[node] = idx
        qids = tuple(qc.find_bit(q).index for q in node.qargs)
        feat = node_feature_vector(qc, node, use_unitary=use_unitary)
        G.add_node(idx, name=node.name, qargs=qids, features=feat)
    for node in op_nodes:
        src = node_map[node]
        for succ in dag.successors(node):
            if succ in node_map:
                G.add_edge(src, node_map[succ], edge_type="dag")
    qubit_to_nodes = defaultdict(list)
    for idx, node in enumerate(op_nodes):
        for q in node.qargs:
            qubit_to_nodes[qc.find_bit(q).index].append(idx)
    for _, node_indices in qubit_to_nodes.items():
        for a, b in zip(node_indices, node_indices[1:]):
            if not G.has_edge(a, b):
                G.add_edge(a, b, edge_type="shared_qubit")
    return G


def graph_to_adjacency(G):
    n = G.number_of_nodes()
    return np.zeros((0, 0)) if n == 0 else nx.to_numpy_array(G, nodelist=sorted(G.nodes()))


def graph_to_feature_matrix(G):
    n = G.number_of_nodes()
    if n == 0:
        return np.zeros((0, 1))
    return np.vstack([G.nodes[idx]["features"] for idx in sorted(G.nodes())])


def _pad_square(A, n):
    if A.shape[0] == n:
        return A
    B = np.zeros((n, n))
    B[:A.shape[0], :A.shape[0]] = A
    return B


def _pad_rows(F, n):
    if F.shape[0] == n:
        return F
    B = np.zeros((n, F.shape[1]))
    B[:F.shape[0], :] = F
    return B


def topology_difference(G_ref, G_tst):
    A_ref, A_tst = graph_to_adjacency(G_ref), graph_to_adjacency(G_tst)
    n = max(A_ref.shape[0], A_tst.shape[0])
    A_ref, A_tst = _pad_square(A_ref, n), _pad_square(A_tst, n)
    return float(np.sum(np.abs(A_tst - A_ref)) / (np.sum(np.abs(A_ref)) + 1e-9))


def node_semantic_difference(G_ref, G_tst):
    F_ref, F_tst = graph_to_feature_matrix(G_ref), graph_to_feature_matrix(G_tst)
    n = max(F_ref.shape[0], F_tst.shape[0])
    F_ref, F_tst = _pad_rows(F_ref, n), _pad_rows(F_tst, n)
    return float(np.sum(np.abs(F_tst - F_ref)) / (np.sum(np.abs(F_ref)) + 1e-9))


def order_difference(ref, test):
    seq_r = [gate_family(inst.operation.name) for inst in ref.data]
    seq_t = [gate_family(inst.operation.name) for inst in test.data]
    n = max(len(seq_r), len(seq_t))
    if n == 0:
        return 0.0
    mism = sum(0 if (seq_r[i] if i < len(seq_r) else None) == (seq_t[i] if i < len(seq_t) else None) else 1
               for i in range(n))
    return mism / n


def interaction_difference(ref, test):
    def bag(qc):
        c = Counter()
        for inst in qc.data:
            if len(inst.qubits) == 2:
                fam = gate_family(inst.operation.name)
                qids = tuple(sorted(qc.find_bit(q).index for q in inst.qubits))
                c[(fam, qids)] += 1
        return c
    br, bt = bag(ref), bag(test)
    keys = set(br) | set(bt)
    diff = sum(abs(br[k] - bt[k]) for k in keys)
    return diff / (sum(br.values()) + 1e-9)


def qubit_usage_difference(ref, test):
    n_q = max(ref.num_qubits, test.num_qubits)
    def uv(qc):
        v = np.zeros(n_q)
        for inst in qc.data:
            for q in inst.qubits:
                v[qc.find_bit(q).index] += 1
        return v / (v.sum() + 1e-9)
    return float(np.sum(np.abs(uv(ref) - uv(test))))


def compute_igsl_generic(ref, test, weights, use_unitary=True, ref_graph=None):
    G_ref = ref_graph if ref_graph is not None else build_labeled_interaction_graph(ref, use_unitary)
    G_tst = build_labeled_interaction_graph(test, use_unitary)
    d_edge = min(1.0, topology_difference(G_ref, G_tst))
    d_node = min(1.0, node_semantic_difference(G_ref, G_tst))
    d_order = min(1.0, order_difference(ref, test))
    d_inter = min(1.0, interaction_difference(ref, test))
    d_usage = min(1.0, qubit_usage_difference(ref, test))
    delta = (weights["edge"] * d_edge + weights["node"] * d_node + weights["order"] * d_order
             + weights["inter"] * d_inter + weights["usage"] * d_usage)
    return round(float(max(0.0, min(1.0, 1.0 - delta))), 6)


# OIS, base (cached) version unchanged, plus a FRESH version for analysis 1
def _dist(counts, shots, keys):
    return np.array([counts.get(k, 0) / shots for k in keys], dtype=float)


def compute_ois(ref, test, cache):
    """Original cached version: reference counts computed once per (circuit,
    anomaly) and reused across severities/replicates. Used for the main
    corpus, as in the original script."""
    if ref.num_qubits > MAX_QUBITS_OIS:
        return None
    rm = ref.copy().measure_all(inplace=False)
    tm = test.copy().measure_all(inplace=False)
    tr = transpile(rm, BACKEND, optimization_level=0)
    tt = transpile(tm, BACKEND, optimization_level=0)
    if "counts" not in cache:
        cache["counts"] = BACKEND.run(tr, shots=SHOTS).result().get_counts()
    cr = cache["counts"]
    ct = BACKEND.run(tt, shots=SHOTS).result().get_counts()
    keys = sorted(set(cr) | set(ct))
    p, q = _dist(cr, SHOTS, keys), _dist(ct, SHOTS, keys)
    jsd = float(jensenshannon(p, q, base=2))
    return round(1.0 - jsd, 6)


def compute_ois_fresh(ref, test, shots):
    """Analysis 1: independent, uncached simulation, both reference and mutant
    are resampled from scratch every call, so repeated calls give an honest
    estimate of sampling variance rather than reusing a cached reference
    distribution."""
    rm = ref.copy().measure_all(inplace=False)
    tm = test.copy().measure_all(inplace=False)
    tr = transpile(rm, BACKEND, optimization_level=0)
    tt = transpile(tm, BACKEND, optimization_level=0)
    cr = BACKEND.run(tr, shots=shots).result().get_counts()
    ct = BACKEND.run(tt, shots=shots).result().get_counts()
    keys = sorted(set(cr) | set(ct))
    p, q = _dist(cr, shots, keys), _dist(ct, shots, keys)
    jsd = float(jensenshannon(p, q, base=2))
    return round(1.0 - jsd, 6)


def shot_noise_robustness_check(ref, test, base_ois):
    """Analysis 1: for a mutant already flagged as near-threshold, resimulate it
    SHOT_NOISE_REPEATS times at the original shot count plus once at
    HIGH_SHOTS, and report whether the detection decision is stable."""
    replicate_scores = [compute_ois_fresh(ref, test, SHOTS) for _ in range(SHOT_NOISE_REPEATS)]
    replicate_scores.append(base_ois)
    high_shot_score = compute_ois_fresh(ref, test, HIGH_SHOTS)

    scores = np.array(replicate_scores)
    base_decision = base_ois < DETECTION_THRESHOLD
    flips = int(np.sum((scores < DETECTION_THRESHOLD) != base_decision))

    return {
        "base_OIS": base_ois,
        "replicate_mean": float(scores.mean()),
        "replicate_std": float(scores.std()),
        "replicate_min": float(scores.min()),
        "replicate_max": float(scores.max()),
        "n_replicates": len(scores),
        "n_decision_flips": flips,
        "high_shot_OIS": high_shot_score,
        "high_shot_decision_matches_base": bool((high_shot_score < DETECTION_THRESHOLD) == base_decision),
    }


# MAIN CORPUS GENERATION (checkpointed; adds corpus_tag + shot-noise flagging)
CORPUS_PATH = os.path.join(OUTPUT_DIR, "full_metric_corpus.csv")
SHOT_NOISE_PATH = os.path.join(OUTPUT_DIR, "shot_noise_robustness.csv")


def run_full_corpus():
    circuits = load_filtered_circuits(ROOT_FOLDER)

    done_names = set()
    rows = []
    if os.path.exists(CORPUS_PATH):
        prev = pd.read_csv(CORPUS_PATH)
        rows = prev.to_dict("records")
        done_names = set(prev["name"].unique())
        print(f"Resuming: {len(done_names)} circuits already completed "
              f"({len(rows)} rows) found in {CORPUS_PATH}")

    shot_noise_rows = []
    if os.path.exists(SHOT_NOISE_PATH):
        shot_noise_rows = pd.read_csv(SHOT_NOISE_PATH).to_dict("records")

    remaining = [c for c in circuits if c[0] not in done_names]
    print(f"{len(remaining)} circuits left to process")

    for name, ref, size_cat, corpus_tag in tqdm(remaining, desc="Building corpus"):
        ref_graph_main = build_labeled_interaction_graph(ref, use_unitary=True)
        ref_graph_no_unitary = build_labeled_interaction_graph(ref, use_unitary=False)
        cache_by_anom = {}

        for anom in ANOMALY_TYPES:
            for sev in SEVERITY_LEVELS:
                test = inject_severity(ref, anom, sev)
                cache = cache_by_anom.setdefault(anom, {})

                try:
                    sis = compute_sis(ref, test)
                    ois = compute_ois(ref, test, cache)

                    igs_main = compute_igsl_generic(ref, test, MAIN_WEIGHTS, True, ref_graph_main)
                    igs_equal = compute_igsl_generic(ref, test, EQUAL_WEIGHTS, True, ref_graph_main)
                    igs_no_unitary = compute_igsl_generic(ref, test, MAIN_WEIGHTS, False, ref_graph_no_unitary)
                    igs_no_usage = compute_igsl_generic(ref, test, NO_USAGE_WEIGHTS, True, ref_graph_main)
                    igs_topo_only = compute_igsl_generic(ref, test, TOPOLOGY_ONLY_WEIGHTS, True, ref_graph_main)

                    gsd = compute_global_structural_distance(ref, test)
                    ejs = compute_edge_jaccard_similarity(ref, test)
                    ges = compute_gate_sequence_edit_similarity(ref, test)
                except Exception as e:
                    print(f"  ! Error on {name} / {anom} / sev={sev}: {e}")
                    continue

                rows.append({
                    "name": name, "size_category": size_cat, "corpus_tag": corpus_tag,
                    "qubits": ref.num_qubits, "gates": len(ref.data),
                    "anomaly": anom, "severity": sev,
                    "SIS": sis, "OIS": ois,
                    "IGS_main": igs_main, "IGS_equal_weights": igs_equal,
                    "IGS_no_unitary": igs_no_unitary, "IGS_no_usage": igs_no_usage,
                    "IGS_topology_only": igs_topo_only,
                    "GSD_baseline": gsd, "EJS_baseline": ejs, "GES_baseline": ges,
                })

                # analysis 1: flag and test near-threshold instances
                if ois is not None and abs(ois - DETECTION_THRESHOLD) <= SHOT_NOISE_BAND:
                    try:
                        robustness = shot_noise_robustness_check(ref, test, ois)
                        robustness.update({"name": name, "anomaly": anom, "severity": sev})
                        shot_noise_rows.append(robustness)
                    except Exception as e:
                        print(f"  ! shot-noise check failed on {name}/{anom}/{sev}: {e}")

        # checkpoint after every circuit
        pd.DataFrame(rows).to_csv(CORPUS_PATH, index=False)
        if shot_noise_rows:
            pd.DataFrame(shot_noise_rows).to_csv(SHOT_NOISE_PATH, index=False)

    df = pd.DataFrame(rows)
    print(f"Saved full corpus: {len(df)} rows -> {CORPUS_PATH}")
    if shot_noise_rows:
        sn_df = pd.DataFrame(shot_noise_rows)
        flip_rate = (sn_df["n_decision_flips"] > 0).mean()
        print(f"Saved shot-noise robustness log: {len(sn_df)} near-threshold "
              f"instances tested -> {SHOT_NOISE_PATH}")
        print(f"  -> decision flip rate among near-threshold instances: {flip_rate:.1%}")
        print(f"  -> mean replicate std near threshold: {sn_df['replicate_std'].mean():.4f}")
    return df


# analysis 2, continuous-OIS correlation battery (matches paper's Table IX/X
# methodology exactly: Pearson r, Spearman rho, quartile-split Cohen's d)
# plus R_squared added throughout.
def continuous_validation_battery(df, candidate_cols, target_col="OIS"):
    results = []
    for col in candidate_cols:
        sub = df.dropna(subset=[col, target_col])
        if len(sub) < 10:
            continue
        x = sub[col].values.astype(float)
        y = sub[target_col].values.astype(float)

        r, p_r = pearsonr(x, y)
        rho, p_rho = spearmanr(x, y)

        q1, q3 = np.quantile(y, [0.25, 0.75])
        deviant = x[y <= q1]   # most behaviorally deviant quartile (low OIS)
        similar = x[y >= q3]   # least deviant quartile (high OIS)
        if len(deviant) > 1 and len(similar) > 1:
            pooled_sd = np.sqrt(
                ((len(deviant) - 1) * deviant.var() + (len(similar) - 1) * similar.var())
                / (len(deviant) + len(similar) - 2)
            )
            cohend = (similar.mean() - deviant.mean()) / pooled_sd if pooled_sd > 0 else np.nan
        else:
            cohend = np.nan

        results.append({
            "Metric": col, "n": len(sub),
            "Pearson_r": round(r, 4), "Pearson_p": p_r,
            "R_squared": round(r ** 2, 4),          # analysis 2
            "Spearman_rho": round(rho, 4), "Spearman_p": p_rho,
            "Cohens_d": round(cohend, 4) if not np.isnan(cohend) else np.nan,
        })
    return pd.DataFrame(results)


ABLATION_COLS = ["IGS_main", "IGS_equal_weights", "IGS_no_unitary",
                  "IGS_no_usage", "IGS_topology_only"]
BASELINE_COLS = ["SIS", "IGS_main", "GSD_baseline", "EJS_baseline", "GES_baseline"]


def run_pooled_analysis(df):
    core = df  # pooled across everything, matching original Table IX/X
    ablation_table = continuous_validation_battery(core, ABLATION_COLS)
    ablation_table.to_csv(os.path.join(OUTPUT_DIR, "table_ablation_pooled.csv"), index=False)
    print("\n=== Pooled IGS Weight Ablation (with R^2) ===")
    print(ablation_table.to_string(index=False))

    baseline_table = continuous_validation_battery(core, BASELINE_COLS)
    baseline_table.to_csv(os.path.join(OUTPUT_DIR, "table_baseline_pooled.csv"), index=False)
    print("\n=== Pooled Baseline Comparison (with R^2) ===")
    print(baseline_table.to_string(index=False))


# analysis 3, operator-stratified ablation and baseline tables
def run_operator_stratified_analysis(df):
    ablation_rows, baseline_rows = [], []
    for op in sorted(df["anomaly"].unique()):
        sub = df[df["anomaly"] == op]

        t1 = continuous_validation_battery(sub, ABLATION_COLS)
        t1["operator"] = op
        ablation_rows.append(t1)

        t2 = continuous_validation_battery(sub, BASELINE_COLS)
        t2["operator"] = op
        baseline_rows.append(t2)

    ablation_by_op = pd.concat(ablation_rows, ignore_index=True) if ablation_rows else pd.DataFrame()
    baseline_by_op = pd.concat(baseline_rows, ignore_index=True) if baseline_rows else pd.DataFrame()

    ablation_by_op.to_csv(os.path.join(OUTPUT_DIR, "table_ablation_by_operator.csv"), index=False)
    baseline_by_op.to_csv(os.path.join(OUTPUT_DIR, "table_baseline_by_operator.csv"), index=False)

    print("\n=== IGS Weight Ablation, stratified by mutation operator ===")
    print(ablation_by_op.to_string(index=False))
    print("\n=== Baseline Comparison, stratified by mutation operator ===")
    print(baseline_by_op.to_string(index=False))

    # Quick, explicit check of the falsifiable prediction: does the full
    # (main) weighting beat topology-only specifically on gate_substitution
    # and gate_reorder, even if it loses in the pooled average?
    print("\n--- Falsifiable-prediction check: IGS_main vs IGS_topology_only "
          "on gate_substitution / gate_reorder ---")
    for op in ["gate_substitution", "gate_reorder"]:
        sub = ablation_by_op[ablation_by_op["operator"] == op]
        if sub.empty:
            continue
        main_r = sub.loc[sub["Metric"] == "IGS_main", "Pearson_r"]
        topo_r = sub.loc[sub["Metric"] == "IGS_topology_only", "Pearson_r"]
        if not main_r.empty and not topo_r.empty:
            print(f"  {op}: IGS_main r={main_r.values[0]:.3f} vs "
                  f"IGS_topology_only r={topo_r.values[0]:.3f}")


# analysis 4, parameterized vs. core circuit generalization check
def run_parameterized_generalization_check(df):
    df = df.copy()
    df["structural_blind_spot"] = df["SIS"] >= DETECTION_THRESHOLD
    df["OIS_detected"] = df["OIS"] < DETECTION_THRESHOLD
    df["IGS_detected"] = df["IGS_main"] < DETECTION_THRESHOLD

    summary = df.groupby("corpus_tag").agg(
        n_circuits=("name", "nunique"),
        n_mutant_instances=("SIS", "size"),
        blind_spot_rate=("structural_blind_spot", "mean"),
        mean_OIS=("OIS", "mean"),
        mean_IGS_main=("IGS_main", "mean"),
        mean_SIS=("SIS", "mean"),
    ).reset_index()

    # detection rate within blind spots, per corpus_tag (mirrors Table VII)
    blind = df[df["structural_blind_spot"]]
    blind_summary = blind.groupby("corpus_tag").agg(
        n_blind_spot_instances=("SIS", "size"),
        OIS_detection_rate_in_blind_spots=("OIS_detected", "mean"),
        IGS_detection_rate_in_blind_spots=("IGS_detected", "mean"),
    ).reset_index()

    merged = summary.merge(blind_summary, on="corpus_tag", how="left")
    merged.to_csv(os.path.join(OUTPUT_DIR, "table_parameterized_vs_core.csv"), index=False)

    print("\n=== Parameterized vs. Core Circuit Generalization Check ===")
    print(merged.to_string(index=False))

    n_param_circuits = summary.loc[summary["corpus_tag"] == "parameterized", "n_circuits"]
    if not n_param_circuits.empty and n_param_circuits.values[0] < 10:
        print(f"\nNOTE: only {n_param_circuits.values[0]} parameterized circuits found. "
              "Report this as a preliminary/small-n generalization signal in the paper, "
              "not as a confirmed finding.")


# MAIN
if __name__ == "__main__":
    print("Building full metric corpus (SIS, IGS variants, OIS, baselines, "
          "corpus_tag, shot-noise flags)...")
    full_df = run_full_corpus()

    print("\nRunning analysis 2: pooled correlation battery with R^2 "
          "(continuous OIS, matches paper's Table IX/X methodology)...")
    run_pooled_analysis(full_df)

    print("\nRunning analysis 3: operator-stratified ablation/baseline tables...")
    run_operator_stratified_analysis(full_df)

    print("\nRunning analysis 4: parameterized vs. core circuit generalization check...")
    run_parameterized_generalization_check(full_df)

    print("\nDone. See:", OUTPUT_DIR)
    print("(Shot-noise robustness results were written incrementally during "
          "corpus generation, see shot_noise_robustness.csv)")
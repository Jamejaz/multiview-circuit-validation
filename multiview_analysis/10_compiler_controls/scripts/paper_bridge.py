"""Bridge from the compiler-control extension to the study's ORIGINAL implementations.

Nothing here re-implements a metric. The six pre-execution measures come from the study code,
executed unchanged except for the two path constants (as in every other step of this repository):
  SIS  = mutation_pipeline.compute_sis
  CISS = mutation_pipeline.compute_igsl_generic(..., MAIN_WEIGHTS, use_unitary=True)   (IGS_main)
  GSS  = mutation_pipeline.compute_global_structural_distance                          (GSD_baseline)
  EJS  = mutation_pipeline.compute_edge_jaccard_similarity
  GES  = mutation_pipeline.compute_gate_sequence_edit_similarity
  GED  = ged_baseline.compute_bipartite_ged_similarity on build_labeled_interaction_graph(.., True)
Behaviour comes from the study's exact engine (03_exact_behavior/exact_engine.py), with the observable the
study's OIS compares: all classical registers of circuit.copy().measure_all(). For a compiled circuit the
appended `meas` register reads, for every logical qubit i, the physical qubit that holds i at the end of
the compiled circuit (TranspileLayout.final_index_layout), so routing and layout do not permute the readout.
"""
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str([_p for _p in _pl.Path(__file__).resolve().parents if (_p / 'repo_paths.py').exists()][0]))
from repo_paths import ANALYSIS, DATA, SRC_ORIG
import types
from pathlib import Path
import numpy as np
from scipy.optimize import linear_sum_assignment

_sys.path.insert(0, str(Path(ANALYSIS) / "03_exact_behavior"))
from exact_engine import exact_distribution, jsd_base2, tvd  # noqa: E402

QB = Path(DATA) / "QASMBench"
SRC = Path(SRC_ORIG) / "mutation_pipeline.py"
GSRC = Path(SRC_ORIG) / "ged_baseline.py"
METRICS = ("SIS", "CISS", "GSS", "EJS", "GES", "GED")

_s = SRC.read_text()
_a, _b = 'ROOT_FOLDER = r"data/QASMBench"', 'OUTPUT_DIR = r"results"'
assert _s.count(_a) == 1 and _s.count(_b) == 1, "path constants not found verbatim"
_s = _s.replace(_a, f'ROOT_FOLDER = r"{QB}"').replace(_b, f'OUTPUT_DIR = r"{Path(ANALYSIS) / "_scratch_v2"}"')
P = types.ModuleType("mutation_pipeline"); P.__file__ = str(SRC)
exec(compile(_s, str(SRC), "exec"), P.__dict__)
_sys.modules["mutation_pipeline"] = P
_g = GSRC.read_text(); _st = _g.index("def compute_bipartite_ged_similarity"); _en = _g.index("# Corpus generation")
_G = {"np": np, "linear_sum_assignment": linear_sum_assignment,
      "graph_to_feature_matrix": P.graph_to_feature_matrix, "GED_ALPHA": 0.5}
exec(_g[_st:_g.rfind("\n# ====", _st, _en)], _G)
ged = _G["compute_bipartite_ged_similarity"]


class RefGraphs:
    """Interaction graph of a fixed left-hand circuit, built once (as the study does for its reference)."""
    def __init__(self, ref):
        self.ref = ref
        self.g = P.build_labeled_interaction_graph(ref, use_unitary=True)


def score_pair(ref, cand, ref_graphs=None):
    """The six original pre-execution scores of (ref, cand). Each is a similarity in [0, 1]."""
    rg = ref_graphs if ref_graphs is not None else RefGraphs(ref)
    return {
        "SIS": float(P.compute_sis(ref, cand)),
        "CISS": float(P.compute_igsl_generic(ref, cand, P.MAIN_WEIGHTS, True, rg.g)),
        "GSS": float(P.compute_global_structural_distance(ref, cand)),
        "EJS": float(P.compute_edge_jaccard_similarity(ref, cand)),
        "GES": float(P.compute_gate_sequence_edit_similarity(ref, cand)),
        "GED": float(ged(rg.g, P.build_labeled_interaction_graph(cand, use_unitary=True))),
    }


def logical_readout_circuit(qc, n_logical):
    """qc plus the study's final all-qubit readout, mapped to logical qubit order.
    Returns (circuit, readout_map) where readout_map[i] = physical qubit read into meas[i]."""
    from qiskit.circuit import ClassicalRegister
    lay = getattr(qc, "layout", None)
    if lay is not None:
        fil = lay.final_index_layout(filter_ancillas=True)
    else:
        fil = list(range(n_logical))
    if len(fil) != n_logical:
        raise ValueError(f"layout maps {len(fil)} qubits, expected {n_logical}")
    out = qc.copy()
    names = {r.name for r in out.cregs}          # same naming rule as QuantumCircuit.measure_all
    name, k = "meas", 0
    while name in names:
        name, k = f"meas{k}", k + 1
    creg = ClassicalRegister(n_logical, name)
    out.add_register(creg)
    out.barrier()
    for i, phys in enumerate(fil):
        out.measure(out.qubits[phys], creg[i])
    return out, list(int(x) for x in fil)


def exact_joint(qc, compiled=False, n_logical=None):
    """Exact joint distribution over all classical registers (the study's OIS observable)."""
    if not compiled:
        j, _m, info = exact_distribution(qc)
        return j, info, list(range(qc.num_qubits))
    circ, rmap = logical_readout_circuit(qc, n_logical)
    j, _m, info = exact_distribution(circ, add_measure_all=False)
    return j, info, rmap


def b_ideal(p, q):
    return 1.0 - jsd_base2(p, q)


# ---------------------------------------------------------------------------------------------------------
# Unitary-fingerprint cache state (needed to reproduce stored CISS and GED values).
# mutation_pipeline._gate_unitary_fingerprint caches fingerprints under (gate name, params) and ignores the
# gate width. For `barrier` the first barrier met in a process fixes the fingerprint used for all later
# barriers (a wide barrier whose Operator fails gives zeros; a narrow one gives an identity fingerprint).
# Stored CISS/GED values were produced by processes that walked the corpus in its row order, so the cache is
# warmed the same way: every reference and its mutants, in full_metric_corpus.csv row order. The warmed
# cache is written once and its keys are recorded; the scoring functions themselves are not changed.
# ---------------------------------------------------------------------------------------------------------
def warm_unitary_cache(cache_file=None, verbose=False):
    import pickle, pandas as pd
    from qiskit import QuantumCircuit
    A = Path(ANALYSIS)
    cache_file = Path(cache_file or A / "10_compiler_controls" / "gate0_reproduction" / "unitary_cache_corpus_order.pkl")
    if cache_file.exists():
        P._UNITARY_CACHE.clear(); P._UNITARY_CACHE.update(pickle.load(open(cache_file, "rb")))
        return cache_file
    assert not P._UNITARY_CACHE, "cache must be warmed in a fresh process"
    P1 = pd.read_csv(A / "02_populations/population_generated.tsv", sep="\t")
    corp = pd.read_csv(Path(SRC_ORIG).parent / "study_results/full_metric_corpus.csv")
    for name in dict.fromkeys(corp.name):
        sub = P1[P1.reference_id == name]
        P.build_labeled_interaction_graph(QuantumCircuit.from_qasm_file(str(QB / sub.reference_path.iloc[0])), True)
        for f in sub.mutant_file:
            P.build_labeled_interaction_graph(QuantumCircuit.from_qasm_file(str(A / "01_mutant_regeneration/regenerated/qasm" / f)), True)
        if verbose: print("warm", name, len(P._UNITARY_CACHE), flush=True)
    cache_file.parent.mkdir(parents=True, exist_ok=True)
    pickle.dump(dict(P._UNITARY_CACHE), open(cache_file, "wb"))
    return cache_file


_WARM = None
def reset_cache_to_warm():
    """Restore the corpus-order cache before each scored pair, so a pair's scores do not depend on which
    compiled circuits were scored before it (gates whose params are not numeric, e.g. `unitary`, share one
    cache key in the original code)."""
    global _WARM
    if _WARM is None:
        warm_unitary_cache(); _WARM = dict(P._UNITARY_CACHE)
    P._UNITARY_CACHE.clear(); P._UNITARY_CACHE.update(_WARM)


def score_pair_timed(ref, cand, ctx):
    """Six original scores plus the wall-clock time of each (seconds). ctx = ref_context(ref).
    The cache is restored to its state right after the left-hand graph was built (warm corpus cache + ref),
    which is the state the study's own code would be in when it scores a mutant against its reference."""
    import time
    ref_graph, snap = ctx
    P._UNITARY_CACHE.clear(); P._UNITARY_CACHE.update(snap)
    out, tm = {}, {}
    t = time.perf_counter(); out["SIS"] = float(P.compute_sis(ref, cand)); tm["SIS"] = time.perf_counter() - t
    t = time.perf_counter(); out["CISS"] = float(P.compute_igsl_generic(ref, cand, P.MAIN_WEIGHTS, True, ref_graph)); tm["CISS"] = time.perf_counter() - t
    t = time.perf_counter(); out["GSS"] = float(P.compute_global_structural_distance(ref, cand)); tm["GSS"] = time.perf_counter() - t
    t = time.perf_counter(); out["EJS"] = float(P.compute_edge_jaccard_similarity(ref, cand)); tm["EJS"] = time.perf_counter() - t
    t = time.perf_counter(); out["GES"] = float(P.compute_gate_sequence_edit_similarity(ref, cand)); tm["GES"] = time.perf_counter() - t
    t = time.perf_counter(); out["GED"] = float(ged(ref_graph, P.build_labeled_interaction_graph(cand, use_unitary=True))); tm["GED"] = time.perf_counter() - t
    return out, tm


def ref_context(qc):
    reset_cache_to_warm()
    g = P.build_labeled_interaction_graph(qc, use_unitary=True)
    return g, dict(P._UNITARY_CACHE)

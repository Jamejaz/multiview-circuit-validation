"""
Replay the 1,140 semantics-preserving controls exactly, verify them against the
stored records, and build a RAW-CIRCUIT-ALIGNED version of each control.

Why: the original controls (semantics_preserving_controls.py) inserted the
identity pair into the *unitary core* of each reference (measurements and barriers
stripped) and scored SIS/CISS against that stripped core, whereas every destructive
mutant was scored against the raw reference circuit. Operating-point calibration
(Step 05 (matched operating points)) needs control scores on the same representation as the mutants.

Control DEFINITION is unchanged: same references, same five identity pairs, same
insertion position (drawn by the same seeded stream), same target qubits. Only the
circuit on which SIS/CISS are *computed* is aligned with the mutant corpus:
  raw-aligned control = raw reference with the identical pair inserted between the
  same two unitary neighbours it sat between in the core.

Replay facts (from the original script, verified here, not assumed):
  * module metric_pipeline (== public main_metric.py) seeds random(42) at import;
    the controls script seeds random(42) again; draws are consumed only by the
    pair-insertion functions.
  * circuit order = metric_pipeline.load_filtered_circuits: small, medium, large
    folders, os.walk order (sorted), same qubit/gate filters.
Acceptance: a control is VERIFIED if stored SIS and IGSL (and the five IGSL
components) are reproduced exactly at stored precision.
"""
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str([_p for _p in _pl.Path(__file__).resolve().parents if (_p / 'repo_paths.py').exists()][0]))
from repo_paths import REPO, ANALYSIS, DATA, ORIG, SRC_ORIG, EXTERNAL  # repository-relative locations
import json, os, random, sys, types, hashlib
from pathlib import Path
import numpy as np, pandas as pd

PKG = Path(str(ANALYSIS))
QB = Path(str(DATA / 'QASMBench'))
MM_SRC = Path(str(SRC_ORIG / 'metric_pipeline.py'))
V2_SRC = Path(str(SRC_ORIG / "mutation_pipeline.py"))
CTRL = Path(str(ORIG / "semantics_preserving_exact_controls.csv"))
SEL = Path(str(ORIG / "seed_selected_circuits.csv"))
OUT = PKG / "01_mutant_regeneration" / "controls_replay"; (OUT / "qasm").mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(PKG / "03_exact_behavior"))
from exact_engine import exact_distribution, jsd_base2, tvd

def load_module(path, name, repl=()):
    s = path.read_text(encoding="utf-8", errors="replace")
    for a, b in repl:
        assert s.count(a) == 1, a
        s = s.replace(a, b)
    mod = types.ModuleType(name); mod.__file__ = str(path)
    exec(compile(s, str(path), "exec"), mod.__dict__)
    return mod

m = load_module(MM_SRC, "metric_pipeline", [('ROOT_FOLDER = "data/circuits"', f'ROOT_FOLDER = r"{QB}"'),
                                                 ('OUTPUT_DIR = "data"', f'OUTPUT_DIR = r"{OUT / "_mm_unused"}"'),
                                                 ('PLOT_DIR = "plots"', f'PLOT_DIR = r"{OUT / "_mm_plots_unused"}"')])
v2 = load_module(V2_SRC, "v2", [
    ('ROOT_FOLDER = r"data/QASMBench"', f'ROOT_FOLDER = r"{QB}"'),
    ('OUTPUT_DIR = r"results"', f'OUTPUT_DIR = r"{OUT / "_v2_unused"}"')])
from qiskit import QuantumCircuit, qasm2
from qiskit.circuit import CircuitInstruction
from qiskit.circuit.library import XGate, HGate, SGate, SdgGate, CXGate, SwapGate
from qiskit.quantum_info import Operator

# replicate make_unitary_core exactly (copied logic), returning the raw index of every kept op
def make_unitary_core(qc):
    core = QuantumCircuit(qc.num_qubits); kept_raw_idx = []; skipped, unsupported = [], []
    for ri, inst in enumerate(qc.data):
        op = inst.operation; name = op.name.lower()
        if name in {"measure", "barrier"}:
            skipped.append(name); continue
        if name == "reset":
            unsupported.append(name); continue
        if name in {"delay", "snapshot", "save_statevector", "save_density_matrix"}:
            unsupported.append(name); continue
        try:
            Operator(op)
        except Exception:
            unsupported.append(name); continue
        qids = [qc.find_bit(q).index for q in inst.qubits]
        try:
            core.append(op.copy(), qids); kept_raw_idx.append(ri)
        except Exception:
            unsupported.append(name)
    if unsupported or len(core.data) == 0:
        return None, None, sorted(set(skipped)), sorted(set(unsupported))
    return core, kept_raw_idx, sorted(set(skipped)), []

PAIRS = {"XX_identity": (XGate, XGate, 1), "HH_identity": (HGate, HGate, 1), "S_Sdg_identity": (SGate, SdgGate, 1),
         "CX_CX_identity": (CXGate, CXGate, 2), "SWAP_SWAP_identity": (SwapGate, SwapGate, 2)}

def insert_pair(qc, ctype):
    """Same random calls, in the same order, as the original insert_*_pair functions."""
    g1, g2, k = PAIRS[ctype]; q = qc.copy()
    pos = random.randint(0, len(q.data))
    if k == 1:
        qb = [random.randint(0, q.num_qubits - 1)]
    else:
        a, b = random.sample(range(q.num_qubits), 2); qb = [a, b]
    q.data.insert(pos, CircuitInstruction(g1(), qubits=[q.qubits[i] for i in qb]))
    q.data.insert(pos + 1, CircuitInstruction(g2(), qubits=[q.qubits[i] for i in qb]))
    return q, pos, qb

def raw_aligned(raw, kept_raw_idx, core_len, pos, qb, ctype):
    g1, g2, _ = PAIRS[ctype]; r = raw.copy()
    raw_pos = kept_raw_idx[pos] if pos < core_len else kept_raw_idx[-1] + 1
    r.data.insert(raw_pos, CircuitInstruction(g1(), qubits=[r.qubits[i] for i in qb]))
    r.data.insert(raw_pos + 1, CircuitInstruction(g2(), qubits=[r.qubits[i] for i in qb]))
    return r, raw_pos

stored = pd.read_csv(CTRL).set_index(["name", "control_type", "repeat"])
random.seed(42)                      # module import seeded 42; script re-seeds 42 (SEED = 42)
_loaded = m.load_filtered_circuits(m.ROOT_FOLDER)
# os.walk order on the original NTFS volume (sorted) differs from Linux os.walk (directory-entry order).
# Circuits that yield no controls consume no random draws, so the stored first-appearance order of the
# 76 control references is exactly the stream order of the original run.
_by = {n: (n, q, s) for n, q, s in _loaded}
circuits = [_by[n] for n in dict.fromkeys(pd.read_csv(CTRL)["name"])]
rows = []; qasm_dir = OUT / "qasm"
for name, qc_raw, size_cat in circuits:
    if qc_raw.num_qubits > 14:
        continue
    core, kept, skipped, unsup = make_unitary_core(qc_raw)
    if core is None:
        continue
    ref_graph = m.build_labeled_interaction_graph(core)
    g_main = v2.build_labeled_interaction_graph(qc_raw, True); g_nou = v2.build_labeled_interaction_graph(qc_raw, False)
    ref_joint, ref_meas, _ = exact_distribution(qc_raw)
    for ctype in PAIRS:
        if PAIRS[ctype][2] == 2 and core.num_qubits < 2:
            continue
        for rep in range(3):
            test, pos, qb = insert_pair(core, ctype)
            sis = m.compute_sis(core, test)
            igsl, de, dn, do, di, du = m.compute_igsl(core, test, ref_graph)
            st = stored.loc[(name, ctype, rep)]
            comp = {"SIS": sis, "IGSL": igsl, "IGSL_edge_diff": de, "IGSL_node_diff": dn, "IGSL_order_diff": do,
                    "IGSL_interaction_diff": di, "IGSL_usage_diff": du}
            mism = [k for k, v in comp.items() if v != st[k]]
            R, raw_pos = raw_aligned(qc_raw, kept, len(core.data), pos, qb, ctype)
            j, mm, _ = exact_distribution(R)
            fn = f"{name[:-5]}__{ctype}__{rep}.qasm"; (qasm_dir / fn).write_text(qasm2.dumps(R))
            rows.append({"name": name, "control_type": ctype, "repeat": rep, "verified": not mism, "mismatch": "|".join(mism),
                         "core_pos": pos, "raw_pos": raw_pos, "qubits_targeted": "-".join(map(str, qb)),
                         "orig_SIS_core": st["SIS"], "orig_CISS_core": st["IGSL"],
                         "raw_SIS": v2.compute_sis(qc_raw, R),
                         "raw_IGS_main": v2.compute_igsl_generic(qc_raw, R, v2.MAIN_WEIGHTS, True, g_main),
                         "raw_IGS_equal_weights": v2.compute_igsl_generic(qc_raw, R, v2.EQUAL_WEIGHTS, True, g_main),
                         "raw_IGS_no_unitary": v2.compute_igsl_generic(qc_raw, R, v2.MAIN_WEIGHTS, False, g_nou),
                         "raw_IGS_no_usage": v2.compute_igsl_generic(qc_raw, R, v2.NO_USAGE_WEIGHTS, True, g_main),
                         "raw_IGS_topology_only": v2.compute_igsl_generic(qc_raw, R, v2.TOPOLOGY_ONLY_WEIGHTS, True, g_main),
                         "raw_GSD": v2.compute_global_structural_distance(qc_raw, R),
                         "raw_EJS": v2.compute_edge_jaccard_similarity(qc_raw, R),
                         "raw_GES": v2.compute_gate_sequence_edit_similarity(qc_raw, R),
                         "raw_B_ideal_joint": 1 - jsd_base2(ref_joint, j), "raw_TVD_joint": tvd(ref_joint, j),
                         "raw_B_ideal_meas": 1 - jsd_base2(ref_meas, mm), "raw_TVD_meas": tvd(ref_meas, mm),
                         "control_file": fn})
    print(f"{name:45s} controls so far {len(rows)}", flush=True)

df = pd.DataFrame(rows); df.to_csv(OUT / "controls_replay.csv", index=False)
summ = {"controls": len(df), "verified": int(df.verified.sum()), "refs": int(df.name.nunique()),
        "max_raw_TVD_joint": float(df.raw_TVD_joint.max()), "min_raw_B_ideal_joint": float(df.raw_B_ideal_joint.min())}
json.dump(summ, open(OUT / "controls_replay_summary.json", "w"), indent=2); print(json.dumps(summ, indent=2))

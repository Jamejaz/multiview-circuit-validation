"""
Regenerate the mutants of the PRIMARY corpus (full_metric_corpus.csv) with the
manuscript-era generator mutation_pipeline.py, and verify each
regenerated mutant against the nine deterministic scores stored for its row.

Method (fixed before looking at any result):
  * The generator's source is executed UNCHANGED except for two path constants
    (ROOT_FOLDER, OUTPUT_DIR), which are redirected to this workspace. The patch
    is recorded in the log. No metric or injection function is modified.
  * Processing order = row order of full_metric_corpus.csv (= sorted QASMBench
    path order, i.e. the order os.walk produced on the original NTFS volume).
  * A single global `random` stream seeded 42, consumed only by inject_severity,
    exactly as in the original run.
  * Resume detection: the original script checkpoints after every circuit and
    skips completed circuits on restart, which re-seeds the stream. For each
    circuit we first try the continuing stream; if any of its 24 rows fails
    verification we retry from a fresh seed-42 stream (a restart at that circuit).
    Whichever reproduces the stored scores is kept and the choice is logged.
  * Acceptance rule: a row is VERIFIED only if all nine stored scalars
    (SIS, IGS_main, IGS_equal_weights, IGS_no_unitary, IGS_no_usage,
    IGS_topology_only, GSD_baseline, EJS_baseline, GES_baseline) are reproduced
    exactly at the stored 6-decimal precision.
Outputs: one OpenQASM 2 file per mutant, a signature table and a verification table.
"""
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str([_p for _p in _pl.Path(__file__).resolve().parents if (_p / 'repo_paths.py').exists()][0]))
from repo_paths import REPO, ANALYSIS, DATA, ORIG, SRC_ORIG, EXTERNAL  # repository-relative locations
import hashlib, json, os, random, sys, time, types
from pathlib import Path
import numpy as np
import pandas as pd

PKG = Path(str(ANALYSIS))
SRC = Path(str(SRC_ORIG / "mutation_pipeline.py"))
QB = Path(str(DATA / 'QASMBench'))
CORPUS = Path(str(ORIG / 'full_metric_corpus.csv'))
SEL = Path(str(ORIG / "seed_selected_circuits.csv"))
OUT = PKG / "01_mutant_regeneration" / "regenerated"
QOUT = OUT / "qasm"
QOUT.mkdir(parents=True, exist_ok=True)

# load generator source with only the two path constants redirected
src = SRC.read_text()
orig_root = 'ROOT_FOLDER = r"data/QASMBench"'
orig_out = 'OUTPUT_DIR = r"results"'
assert src.count(orig_root) == 1 and src.count(orig_out) == 1, "path constants not found verbatim"
patched = src.replace(orig_root, f'ROOT_FOLDER = r"{QB}"').replace(orig_out, f'OUTPUT_DIR = r"{OUT / "_v2_outputdir_unused"}"')
P = types.ModuleType("v2"); P.__file__ = str(SRC)
exec(compile(patched, str(SRC), "exec"), P.__dict__)
from qiskit import QuantumCircuit, qasm2

corp = pd.read_csv(CORPUS)
sel = pd.read_csv(SEL); sel["fname"] = sel["name"].str.split("/").str[-1]
relpath = dict(zip(sel.fname, sel.name))
order = list(dict.fromkeys(corp["name"]))
SCAL = ["SIS", "IGS_main", "IGS_equal_weights", "IGS_no_unitary", "IGS_no_usage",
        "IGS_topology_only", "GSD_baseline", "EJS_baseline", "GES_baseline"]
stored = corp.set_index(["name", "anomaly", "severity"])

def scores(ref, test, g_main, g_nou):
    return {
        "SIS": P.compute_sis(ref, test),
        "IGS_main": P.compute_igsl_generic(ref, test, P.MAIN_WEIGHTS, True, g_main),
        "IGS_equal_weights": P.compute_igsl_generic(ref, test, P.EQUAL_WEIGHTS, True, g_main),
        "IGS_no_unitary": P.compute_igsl_generic(ref, test, P.MAIN_WEIGHTS, False, g_nou),
        "IGS_no_usage": P.compute_igsl_generic(ref, test, P.NO_USAGE_WEIGHTS, True, g_main),
        "IGS_topology_only": P.compute_igsl_generic(ref, test, P.TOPOLOGY_ONLY_WEIGHTS, True, g_main),
        "GSD_baseline": P.compute_global_structural_distance(ref, test),
        "EJS_baseline": P.compute_edge_jaccard_similarity(ref, test),
        "GES_baseline": P.compute_gate_sequence_edit_similarity(ref, test),
    }

def run_circuit(name, ref, state):
    random.setstate(state)
    g_main = P.build_labeled_interaction_graph(ref, use_unitary=True)
    g_nou = P.build_labeled_interaction_graph(ref, use_unitary=False)
    rows, muts = [], []
    for anom in P.ANOMALY_TYPES:
        for sev in P.SEVERITY_LEVELS:
            test = P.inject_severity(ref, anom, sev)
            sc = scores(ref, test, g_main, g_nou)
            st = stored.loc[(name, anom, sev)]
            mism = [k for k in SCAL if not np.isclose(sc[k], st[k], rtol=0, atol=5e-7)]
            exact = [k for k in SCAL if sc[k] == st[k]]
            rows.append({"name": name, "anomaly": anom, "severity": sev,
                         **{f"regen_{k}": sc[k] for k in SCAL},
                         "n_exact": len(exact), "n_mismatch": len(mism), "mismatch": "|".join(mism)})
            muts.append(test)
    return rows, muts, random.getstate()

random.seed(P.RANDOM_SEED)
fresh = random.getstate()
state = fresh
log, allrows, sigrows = [], [], []
t0 = time.time()
for i, name in enumerate(order):
    path = QB / relpath[name]
    ref = QuantumCircuit.from_qasm_file(str(path))
    rows, muts, end_state = run_circuit(name, ref, state)
    mode = "continuing_stream"
    if any(r["n_mismatch"] for r in rows):
        rows2, muts2, end2 = run_circuit(name, ref, fresh)
        if sum(r["n_mismatch"] == 0 for r in rows2) > sum(r["n_mismatch"] == 0 for r in rows):
            rows, muts, end_state, mode = rows2, muts2, end2, "fresh_seed42_restart"
    state = end_state
    nver = sum(r["n_mismatch"] == 0 for r in rows)
    log.append({"idx": i, "name": name, "stream": mode, "rows_verified": nver})
    for r, m in zip(rows, muts):
        r["stream"] = mode
        txt = qasm2.dumps(m)
        sig = hashlib.sha256(txt.encode()).hexdigest()
        fn = f"{name[:-5]}__{r['anomaly']}__{r['severity']}.qasm"
        (QOUT / fn).write_text(txt)
        ref_txt = qasm2.dumps(ref)
        sigrows.append({"name": name, "anomaly": r["anomaly"], "severity": r["severity"],
                        "mutant_file": fn, "mutant_sha256": sig,
                        "reference_sha256": hashlib.sha256(ref_txt.encode()).hexdigest(),
                        "identical_instruction_list": txt == ref_txt,
                        "qiskit_circuit_equal": bool(m == ref),
                        "mutant_n_instructions": len(m.data), "reference_n_instructions": len(ref.data)})
    allrows += rows
    print(f"[{i+1:3d}/133] {name:40s} {mode:22s} verified {nver:2d}/24  t={time.time()-t0:7.1f}s", flush=True)

pd.DataFrame(allrows).to_csv(OUT / "regeneration_verification.csv", index=False)
pd.DataFrame(sigrows).to_csv(OUT / "mutant_signatures.csv", index=False)
pd.DataFrame(log).to_csv(OUT / "regeneration_stream_log.csv", index=False)
v = pd.DataFrame(allrows)
summary = {"rows": len(v), "rows_verified_all9": int((v.n_mismatch == 0).sum()),
           "rows_all9_bit_exact": int((v.n_exact == 9).sum()),
           "circuits_fresh_restart": [l["name"] for l in log if l["stream"] == "fresh_seed42_restart"],
           "patch": {"ROOT_FOLDER": str(QB), "OUTPUT_DIR": str(OUT / "_v2_outputdir_unused")},
           "python": sys.version, "runtime_sec": round(time.time() - t0, 1)}
json.dump(summary, open(OUT / "regeneration_summary.json", "w"), indent=2)
print(json.dumps(summary, indent=2))

"""
Step 04 (cross-view) support: per-mutant component values of SIS and CISS (manuscript-era v2 definitions, unchanged),
computed on the fingerprint-verified regenerated mutants of P1. Used only for the representation-capability map.
Verification: recomposed SIS and IGS_main must equal the stored values (atol 5e-7).
"""
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str([_p for _p in _pl.Path(__file__).resolve().parents if (_p / 'repo_paths.py').exists()][0]))
from repo_paths import REPO, ANALYSIS, DATA, ORIG, SRC_ORIG, EXTERNAL  # repository-relative locations
import sys, types, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd

PKG = Path(str(ANALYSIS))
QB = Path(str(DATA / 'QASMBench'))
MQ = PKG / "01_mutant_regeneration/regenerated/qasm"
SRC = Path(str(SRC_ORIG / "mutation_pipeline.py"))
OUT = PKG / "04_cross_view"; OUT.mkdir(exist_ok=True)
CORPUS = Path(str(ORIG / 'full_metric_corpus.csv'))
_P = None
def v2():
    global _P
    if _P is None:
        s = SRC.read_text()
        s = s.replace('ROOT_FOLDER = r"data/QASMBench"', f'ROOT_FOLDER = r"{QB}"')
        s = s.replace('OUTPUT_DIR = r"results"', f'OUTPUT_DIR = r"{OUT / "_v2_unused"}"')
        _P = types.ModuleType("v2"); exec(compile(s, str(SRC), "exec"), _P.__dict__)
    return _P

def work(job):
    ref_path, rows = job
    from qiskit import QuantumCircuit
    P = v2(); ref = QuantumCircuit.from_qasm_file(str(QB / ref_path))
    G_ref = P.build_labeled_interaction_graph(ref, True)
    nd = lambda a, b: abs(a - b) / max(b, 1)
    v_ref = P._dag_feature_vector(ref); out = []
    for r in rows:
        t = QuantumCircuit.from_qasm_file(str(MQ / r["mutant_file"]))
        G_t = P.build_labeled_interaction_graph(t, True)
        c = {"sis_d_gate": nd(len(t.data), len(ref.data)), "sis_d_depth": nd(t.depth(), ref.depth()),
             "sis_d_cx": nd(t.count_ops().get("cx", 0), ref.count_ops().get("cx", 0))}
        v_t = P._dag_feature_vector(t)
        c["sis_d_topo"] = float(np.sum(np.abs(v_t - v_ref)) / (np.sum(np.abs(v_ref)) + 1e-9))
        c["ciss_d_edge"] = min(1.0, P.topology_difference(G_ref, G_t)); c["ciss_d_node"] = min(1.0, P.node_semantic_difference(G_ref, G_t))
        c["ciss_d_order"] = min(1.0, P.order_difference(ref, t)); c["ciss_d_inter"] = min(1.0, P.interaction_difference(ref, t))
        c["ciss_d_usage"] = min(1.0, P.qubit_usage_difference(ref, t))
        sis = round(float(max(0, min(1, 1 - 0.25 * (c["sis_d_gate"] + c["sis_d_depth"] + c["sis_d_cx"] + c["sis_d_topo"])))), 6)
        W = P.MAIN_WEIGHTS
        ciss = round(float(max(0, min(1, 1 - (W["edge"] * c["ciss_d_edge"] + W["node"] * c["ciss_d_node"] + W["order"] * c["ciss_d_order"]
                                             + W["inter"] * c["ciss_d_inter"] + W["usage"] * c["ciss_d_usage"])))), 6)
        c["mutant_file"] = r["mutant_file"]; c["recomposed_ok"] = bool(abs(sis - r["SIS"]) < 5e-7 and abs(ciss - r["IGS_main"]) < 5e-7)
        c["mutant_id"] = r["mutant_id"]; out.append(c)
    return out

if __name__ == "__main__":
    P1 = pd.read_csv(PKG / "02_populations/population_generated.tsv", sep="\t")
    corp = pd.read_csv(CORPUS).rename(columns={"name": "reference_id", "anomaly": "operator"})
    d = P1.merge(corp[["reference_id", "operator", "severity", "SIS", "IGS_main"]], on=["reference_id", "operator", "severity"])
    jobs = [(g.reference_path.iloc[0], g[["mutant_id", "mutant_file", "SIS", "IGS_main"]].to_dict("records")) for _, g in d.groupby("reference_id")]
    jobs.sort(key=lambda j: -len(j[1][0]["mutant_file"]))
    rows = []; t0 = time.time()
    for k, out in enumerate(map(work, jobs), 1):          # sequential (see Step 03 (exact behavior) pool OOM note)
        rows += out
        if k % 10 == 0: print(k, round(time.time() - t0), flush=True)
    df = pd.DataFrame(rows); df.to_csv(OUT / "component_values_P1.csv", index=False)
    print("rows", len(df), "recomposed_ok", int(df.recomposed_ok.sum()))

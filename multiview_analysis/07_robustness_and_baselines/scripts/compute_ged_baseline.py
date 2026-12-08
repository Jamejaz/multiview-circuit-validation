"""GED baseline (existing implementation, ged_baseline.py, unchanged) applied to
 (a) a verification sample of regenerated P3 mutants -> must reproduce the stored GED_baseline values,
 (b) all 1,140 raw-aligned semantics-preserving controls (needed for a like-for-like control flag rate / AUC).
No metric is modified; the GED function source is executed from the original file."""
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str([_p for _p in _pl.Path(__file__).resolve().parents if (_p / 'repo_paths.py').exists()][0]))
from repo_paths import REPO, ANALYSIS, DATA, ORIG, SRC_ORIG, EXTERNAL  # repository-relative locations
import sys, types, random, time
from pathlib import Path
import pandas as pd, numpy as np
PKG = Path(str(ANALYSIS))
QB = Path(str(DATA / 'QASMBench'))
SRC = Path(str(SRC_ORIG / "mutation_pipeline.py"))
GSRC = Path(str(SRC_ORIG / 'ged_baseline.py'))
s = SRC.read_text()
s = s.replace('ROOT_FOLDER = r"data/QASMBench"', f'ROOT_FOLDER = r"{QB}"')
SCR = ANALYSIS / "_scratch_v2"
s = s.replace('OUTPUT_DIR = r"results"', f'OUTPUT_DIR = r"{SCR}"')
P = types.ModuleType("mutation_pipeline"); exec(compile(s, str(SRC), "exec"), P.__dict__)
sys.modules["mutation_pipeline"] = P
g = GSRC.read_text(); start = g.index("def compute_bipartite_ged_similarity"); end = g.index("# Corpus generation")
G = {"np": np, "linear_sum_assignment": __import__("scipy.optimize", fromlist=["linear_sum_assignment"]).linear_sum_assignment,
     "graph_to_feature_matrix": P.graph_to_feature_matrix, "GED_ALPHA": 0.5}
exec(g[start:g.rfind("\n# ====", start, end)], G)
ged = G["compute_bipartite_ged_similarity"]
from qiskit import QuantumCircuit
# (a) verification sample
x = pd.read_csv(PKG / "04_cross_view/cross_view_P3.csv"); P1 = pd.read_csv(PKG / "02_populations/population_generated.tsv", sep="\t")
x = x.merge(P1[["mutant_id", "mutant_file", "reference_path"]], on="mutant_id")
# Stored GED_baseline reproduces for only 41/60 sampled mutants (ISS-7: the GED run's mutant stream is not the
# corpus stream), so GED is recomputed here on every fingerprint-verified P3 mutant.
res = []; t0 = time.time(); last = None
for i, r in enumerate(x.sort_values("reference_id").itertuples()):
    if r.reference_id != last:
        ref = QuantumCircuit.from_qasm_file(str(QB / r.reference_path)); gref = P.build_labeled_interaction_graph(ref, True); last = r.reference_id
    m = QuantumCircuit.from_qasm_file(str(PKG / "01_mutant_regeneration/regenerated/qasm" / r.mutant_file))
    v = ged(gref, P.build_labeled_interaction_graph(m, True))
    res.append({"mutant_id": r.mutant_id, "GED_recomputed": v, "GED_stored": r.GED_baseline})
    if i % 200 == 0: print("P3", i, round(time.time() - t0), flush=True)
R = pd.DataFrame(res); R.to_csv(PKG / "07_robustness_and_baselines/ged_P3_recomputed.csv", index=False)
ok = int((R.GED_recomputed - R.GED_stored).abs().lt(5e-7).sum()); smp = R
print("GED stored reproduced", ok, "/", len(R), flush=True)
# (b) controls
P4 = pd.read_csv(PKG / "02_populations/population_semantics_controls.tsv", sep="\t")
sel = pd.read_csv(str(ORIG / "seed_selected_circuits.csv"))
rel = dict(zip(sel.name.str.split("/").str[-1], sel.name))
out = []; t0 = time.time(); cache = {}
for i, r in enumerate(P4.itertuples()):
    if r.reference_id not in cache:
        ref = QuantumCircuit.from_qasm_file(str(QB / rel[r.reference_id])); cache = {r.reference_id: P.build_labeled_interaction_graph(ref, True)}
    c = QuantumCircuit.from_qasm_file(str(PKG / "01_mutant_regeneration/controls_replay/qasm" / r.control_file))
    out.append({"control_id": r.control_id, "raw_GED": ged(cache[r.reference_id], P.build_labeled_interaction_graph(c, True))})
    if i % 100 == 0: print(i, round(time.time() - t0), flush=True)
pd.DataFrame(out).to_csv(PKG / "07_robustness_and_baselines/ged_controls_raw_aligned.csv", index=False)
pd.DataFrame({"verified": [ok], "sample": [len(smp)]}).to_csv(PKG / "07_robustness_and_baselines/ged_verification.csv", index=False)
print("done", flush=True)

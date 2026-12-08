"""Check that the depth-first (low-memory) mode of the exact engine gives the same distribution as the
breadth-first mode on every reference and on every P3 mutant whose BFS run completed (all except bv_n14 pair)."""
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str([_p for _p in _pl.Path(__file__).resolve().parents if (_p / 'repo_paths.py').exists()][0]))
from repo_paths import REPO, ANALYSIS, DATA, ORIG, SRC_ORIG, EXTERNAL  # repository-relative locations
import sys, json, gzip
from pathlib import Path
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from exact_engine import exact_distribution, tvd
from qiskit import QuantumCircuit
QB = Path(str(DATA / 'QASMBench')); PKG = Path(str(ANALYSIS))
MQ = PKG / "01_mutant_regeneration/regenerated/qasm"
sel = pd.read_csv(str(ORIG / "seed_selected_circuits.csv")); sel = sel[sel.ois_eligible]
sig = pd.read_csv(PKG / "01_mutant_regeneration/regenerated/mutant_signatures.csv")
worst = 0.0; n = 0; nd = 0
for rel in sel.name:
    fn = rel.split("/")[-1]
    if fn.startswith("bv_n14"): continue
    circs = [QuantumCircuit.from_qasm_file(str(QB / rel))] + [QuantumCircuit.from_qasm_file(str(MQ / f)) for f in sig[sig.name == fn].mutant_file]
    for c in circs:
        a, _, ia = exact_distribution(c, mode="bfs"); b, _, ib = exact_distribution(c, mode="dfs")
        worst = max(worst, tvd(a, b)); n += 1; nd += ia["branch_measures"] > 0
res = {"circuits_compared": n, "with_branching": int(nd), "max_tvd_bfs_vs_dfs": worst}
json.dump(res, open(PKG / "03_exact_behavior/validation/V6_dfs_equals_bfs.json", "w"), indent=2); print(res)

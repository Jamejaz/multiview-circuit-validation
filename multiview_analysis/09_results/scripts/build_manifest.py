"""artifact_manifest.tsv: SHA-256 of every analysis artifact (scripts, data and results).
Circuit folders (regenerated mutants, control QASM) and the exact-distribution folder are listed once each with a
digest over their sorted per-file hashes, plus file count."""
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str([_p for _p in _pl.Path(__file__).resolve().parents if (_p / 'repo_paths.py').exists()][0]))
from repo_paths import REPO, ANALYSIS, DATA, ORIG, SRC_ORIG, EXTERNAL  # repository-relative locations
import hashlib, os, datetime
from pathlib import Path
import pandas as pd
PKG = Path(str(ANALYSIS))
SKIP = {".venv_pinned", ".venv_orig", "_external_src", "__pycache__"}
FOLD = [PKG / "01_mutant_regeneration/regenerated/qasm", PKG / "01_mutant_regeneration/controls_replay/qasm", PKG / "03_exact_behavior/exact_distributions/dists", PKG / "11_revision_checks/first_order/qasm", PKG / "12_hardware_q50/data/circuits", PKG / "12_hardware_q50/results/PILOT/raw", PKG / "12_hardware_q50/results/S1/raw", PKG / "12_hardware_q50/results/S2/raw"]
def h(p): return hashlib.sha256(p.read_bytes()).hexdigest()
rows = []
for f in sorted(PKG.rglob("*")):
    if not f.is_file() or any(s in f.parts for s in SKIP) or f.suffix == ".zip": continue
    if any(str(f).startswith(str(d) + os.sep) for d in FOLD): continue
    rel = f.relative_to(PKG); top = rel.parts[0]
    kind = "script" if f.suffix == ".py" else "log" if top == "logs" else "report" if f.suffix == ".md" else "data/result"
    rows.append({"path": str(rel), "kind": kind, "bytes": f.stat().st_size, "sha256": h(f)})
for d in FOLD:
    fs = sorted(p for p in d.iterdir() if p.is_file())
    dig = hashlib.sha256("".join(p.name + h(p) for p in fs).encode()).hexdigest()
    rows.append({"path": str(d.relative_to(PKG)) + "/", "kind": f"folder ({len(fs)} files; digest of name+sha256)", "bytes": sum(p.stat().st_size for p in fs), "sha256": dig})
ext = [("Muskit repository", "_external_src/muskit", "git commit 5e697b4 (Simula-COMPLEX/muskit)")]
for n, p, c in ext:
    rows.append({"path": p, "kind": "external source (not redistributed)", "bytes": None, "sha256": c})
env = {"python": "3.11.15", "qiskit": "2.3.1", "qiskit-aer": "0.17.2", "numpy": "1.26.4", "scipy": "1.17.1", "networkx": "3.6.1", "pandas": "2.2.2"}
rows.append({"path": "environment (requirements.txt)", "kind": "environment", "bytes": None, "sha256": "; ".join(f"{k}={v}" for k, v in env.items())})
df = pd.DataFrame(rows); df["generated"] = datetime.datetime.now().isoformat(timespec="seconds")
df.to_csv(PKG / "09_results/artifact_manifest.tsv", sep="\t", index=False); print(len(df))

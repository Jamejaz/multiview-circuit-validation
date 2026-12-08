"""Same-stage scores: the six pre-execution measures computed on the native circuits that were
executed on Q50, each against the executed native reference (stage-aligned comparison).

python scripts/06_native_scores.py [repository_root] [session]     (defaults: repository root, S1)
"""
import csv, json, os, sys, time, warnings
warnings.filterwarnings("ignore")
_PKG = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REPO = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.dirname(_PKG))
SESSION = sys.argv[2] if len(sys.argv) > 2 else "S1"
sys.path.insert(0, os.path.join(REPO, "multiview_analysis", "10_compiler_controls", "scripts"))
import paper_bridge as PB
from qiskit import qpy
HERE = os.path.dirname(os.path.abspath(__file__)); PKG = os.path.dirname(HERE)
S = os.path.join(PKG, "results", SESSION)
out = []
t0 = time.time()
for f in sorted(os.listdir(S)):
    if not f.endswith(".qpy"):
        continue
    circs = qpy.load(open(os.path.join(S, f), "rb"))
    ref = [c for c in circs if c.name.endswith("__REF")][0]
    rg = PB.RefGraphs(ref)
    for c in circs:
        if c is ref:
            continue
        sc = PB.score_pair(ref, c, rg)
        out.append({"circuit_id": c.name, **{f"native_{k}": v for k, v in sc.items()}})
    print(f, len(circs), round(time.time() - t0), flush=True)
with open(os.path.join(S, "native_scores.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)
print("rows", len(out))

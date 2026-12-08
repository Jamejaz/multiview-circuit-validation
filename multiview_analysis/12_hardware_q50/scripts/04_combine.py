"""Step 4: combine two analyzed sessions (no QPU time; needs only numpy).

Reports how often the two sessions agree on each detection (agreement and Cohen's kappa), the
session-to-session correlation of the hardware distances, and the RQ5 rates for circuits detected
in both sessions (conservative) and in either session.

python scripts/04_combine.py --sessions S1,S2
"""
import argparse, csv, json, math, os, sys
from collections import defaultdict
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import q50_common as C

ap = argparse.ArgumentParser()
ap.add_argument("--sessions", default="S1,S2")
a = ap.parse_args()
s1, s2 = a.sessions.split(",")

def load(s):
    p = os.path.join(C.RESULTS, s, "per_circuit.csv")
    if not os.path.exists(p):
        raise SystemExit(f"{p} missing: run 03_analyze.py --session {s} first")
    return {r["circuit_id"]: r for r in csv.DictReader(open(p))}

A, B = load(s1), load(s2)
ids = sorted(set(A) & set(B))
if not ids:
    raise SystemExit("no circuits in common")

def rank(x):
    x = np.asarray(x, float); o = np.argsort(x, kind="mergesort"); r = np.empty(len(x)); xs = x[o]; i = 0
    while i < len(x):
        j = i
        while j + 1 < len(x) and xs[j + 1] == xs[i]:
            j += 1
        r[o[i:j + 1]] = 0.5 * (i + j) + 1; i = j + 1
    return r

da = np.array([int(A[i]["detected"]) for i in ids]); db = np.array([int(B[i]["detected"]) for i in ids])
agree = float(np.mean(da == db)); pa, pb = da.mean(), db.mean()
pe = pa * pb + (1 - pa) * (1 - pb)
kappa = float((agree - pe) / (1 - pe)) if pe < 1 else float("nan")
ja = np.array([float(A[i]["hw_JSD"]) for i in ids]); jb = np.array([float(B[i]["hw_JSD"]) for i in ids])
rho = float(np.corrcoef(rank(ja), rank(jb))[0, 1])

rows = []
for i in ids:
    r = dict(A[i]); r["det_S1"] = int(A[i]["detected"]); r["det_S2"] = int(B[i]["detected"])
    r["det_both"] = int(r["det_S1"] and r["det_S2"]); r["det_either"] = int(r["det_S1"] or r["det_S2"])
    r["hw_JSD_S2"] = B[i]["hw_JSD"]
    rows.append(r)

def rates(sub):
    n = len(sub)
    return {"n": n, **{k: (sum(r[k] for r in sub), n) for k in ("det_S1", "det_S2", "det_both", "det_either")}}

out = {"sessions": [s1, s2], "circuits": len(ids), "agreement": agree, "kappa": kappa, "spearman_hw_JSD": rho}
mut = [r for r in rows if r["kind"] == "mutant"]; ctl = [r for r in rows if r["kind"] == "control"]
out["mutants_by_operator_ideal_changed"] = {op: rates([r for r in mut if r["operator"] == op and r["ideal_changed"] == "1"])
                                            for op in sorted({r["operator"] for r in mut})}
out["mutants_by_operator_ideal_identical"] = {op: rates([r for r in mut if r["operator"] == op and r["ideal_identical"] == "1"])
                                              for op in sorted({r["operator"] for r in mut})}
out["missed_by_SIS_CISS_ideal_changed"] = rates([r for r in mut if r["missed_SIS_CISS"] == "1" and r["ideal_changed"] == "1"])
out["controls_by_type"] = {ct: rates([r for r in ctl if r["control_type"] == ct]) for ct in sorted({r["control_type"] for r in ctl})}
out["controls_all"] = rates(ctl)
json.dump(out, open(os.path.join(C.RESULTS, f"combined_{s1}_{s2}.json"), "w"), indent=1)
with open(os.path.join(C.RESULTS, f"combined_{s1}_{s2}.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)

def fmt(v):
    return " | ".join(f"{v[k][0]}/{v[k][1]}" for k in ("det_S1", "det_S2", "det_both", "det_either"))
L = [f"# Combined {s1} and {s2}\n", f"Circuits in both sessions: {len(ids)}",
     f"Agreement of detection decisions: {agree:.3f} (Cohen's kappa {kappa:.3f})",
     f"Spearman correlation of hardware distances between sessions: {rho:.3f}\n",
     "## Mutants with changed ideal output\n", f"| Operator | {s1} | {s2} | both | either |", "|---|---|---|---|---|"]
L += [f"| {op} | {fmt(v)} |" for op, v in out["mutants_by_operator_ideal_changed"].items()]
L += [f"| missed by SIS and CISS | {fmt(out['missed_by_SIS_CISS_ideal_changed'])} |", "",
      "## Mutants with identical ideal output\n", f"| Operator | {s1} | {s2} | both | either |", "|---|---|---|---|---|"]
L += [f"| {op} | {fmt(v)} |" for op, v in out["mutants_by_operator_ideal_identical"].items() if v["n"]]
L += ["", "## Cancelling-pair controls\n", f"| Control | {s1} | {s2} | both | either |", "|---|---|---|---|---|"]
L += [f"| {ct} | {fmt(v)} |" for ct, v in out["controls_by_type"].items()]
L += [f"| all | {fmt(out['controls_all'])} |"]
open(os.path.join(C.RESULTS, f"combined_{s1}_{s2}.md"), "w").write("\n".join(L) + "\n")
print("\n".join(L))

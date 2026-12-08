"""Step 1: transpile the circuit set for one session on Q50 (no QPU time).

For each reference, the physical qubits are chosen once (Qiskit optimization level 3 on the
reference, which uses the backend's current error data if the target provides it). The
reference, its mutants and its controls are then all transpiled with that fixed initial
layout at optimization level 0, so no inserted gate pair is merged or cancelled and every
circuit of a reference runs on the same physical qubits.

python scripts/01_build_session.py --session S1
python scripts/01_build_session.py --session PILOT --refs qft_n4 --max-mutants 10 --controls first

References whose .qpy file already exists are kept as they are (they may already have run), so the
script can be called again after a crash and only builds what is missing.
"""
import argparse, csv, json, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import q50_common as C
from qiskit import transpile, qpy

ap = argparse.ArgumentParser()
ap.add_argument("--session", required=True)
ap.add_argument("--refs", default="", help="comma-separated reference names (default: all 26)")
ap.add_argument("--max-mutants", type=int, default=0, help="per reference, 0 = all")
ap.add_argument("--controls", choices=["all", "first", "none"], default="all",
                help="all = 15 per reference; first = one placement of each of the 5 pair types")
ap.add_argument("--seed", type=int, default=2026)
ap.add_argument("--force", action="store_true", help="rebuild references whose .qpy already exists")
ap.add_argument("--url"); ap.add_argument("--device", default="q50")
a = ap.parse_args()

S = os.path.join(C.RESULTS, a.session); os.makedirs(S, exist_ok=True)
LOG = os.path.join(S, "build_log.jsonl")
rows = C.read_manifest()
refs = sorted({r["reference"] for r in rows})
if a.refs:
    want = a.refs.split(",")
    missing = [w for w in want if w not in refs]
    if missing:
        raise SystemExit("unknown references: " + ", ".join(missing))
    refs = want

def physical_layout(t, qc):
    """Physical qubit of each circuit qubit, in order. Avoids TranspileLayout.initial_index_layout,
    which raises IndexError in Qiskit 2.1.2 for some circuits."""
    il = t.layout.initial_layout
    try:
        return [int(il[q]) for q in qc.qubits]
    except Exception:
        order = sorted(t.layout.input_qubit_mapping.items(), key=lambda kv: kv[1])
        return [int(il[q]) for q, _ in order][:qc.num_qubits]


def row_for(tc, rid, layout):
    ops = dict(tc.count_ops())
    n2q = sum(1 for ins in tc.data if ins.operation.num_qubits == 2 and ins.operation.name != "barrier")
    n1q = sum(1 for ins in tc.data if ins.operation.num_qubits == 1 and ins.operation.name not in ("measure", "barrier"))
    m = man_by_id[tc.name]
    return {"session": a.session, "circuit_id": tc.name, "reference": rid, "kind": m["kind"],
            "layout": " ".join(map(str, layout)), "native_2q": n2q, "native_1q": n1q,
            "depth": tc.depth(), "ops": json.dumps(ops, sort_keys=True)}


def write_manifest():
    """Written after every reference, so a crash never loses the rows already built."""
    if not build_rows:
        return
    with open(os.path.join(S, "build_manifest.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(build_rows[0].keys())); w.writeheader(); w.writerows(build_rows)


man_by_id = {r["circuit_id"]: r for r in rows}
old_layouts = {}
if os.path.exists(LOG):
    for line in open(LOG):
        try:
            d = json.loads(line)
        except ValueError:
            continue
        if d.get("step") == "built":
            old_layouts[d["reference"]] = d["layout"]

backend, url, src = C.get_backend(a.url, a.device)
C.log(LOG, {"step": "start", "session": a.session, "backend": getattr(backend, "name", "?"), "references": refs})
rng = random.Random(a.seed)
build_rows = []
for rid in refs:
    group = [r for r in rows if r["reference"] == rid]
    ref_row = [r for r in group if r["kind"] == "reference"][0]
    muts = [r for r in group if r["kind"] == "mutant"]
    if a.max_mutants and len(muts) > a.max_mutants:
        muts = rng.sample(muts, a.max_mutants)
    ctls = [r for r in group if r["kind"] == "control"]
    if a.controls == "first":
        ctls = [r for r in ctls if r["location"] == "0"]
    elif a.controls == "none":
        ctls = []
    sel = [ref_row] + sorted(muts, key=lambda r: r["circuit_id"]) + sorted(ctls, key=lambda r: r["circuit_id"])

    qpy_path = os.path.join(S, f"{rid}.qpy")
    if os.path.exists(qpy_path) and not a.force:
        # already built (and possibly already run): keep exactly these circuits
        with open(qpy_path, "rb") as f:
            circuits = qpy.load(f)
        layout = old_layouts.get(rid, [])
        for tc in circuits:
            build_rows.append(row_for(tc, rid, layout))
        C.log(LOG, {"step": "kept_existing", "reference": rid, "circuits": len(circuits), "layout": layout})
        write_manifest()
        continue
    ref_qc = C.load_qasm(ref_row)
    t_ref = transpile(ref_qc, backend=backend, optimization_level=3, seed_transpiler=a.seed)
    layout = physical_layout(t_ref, ref_qc)
    circuits, notes = [], []
    for r in sel:
        qc = C.load_qasm(r)
        tc = transpile(qc, backend=backend, initial_layout=layout, optimization_level=0,
                       routing_method="sabre", seed_transpiler=a.seed)
        tc.name = r["circuit_id"]
        circuits.append(tc)
        build_rows.append(row_for(tc, rid, layout))
    # check: every control keeps its inserted pair (more native gates than the reference)
    ref_b = build_rows[-len(sel)]
    for b in build_rows[-len(sel):]:
        if b["kind"] == "control" and (b["native_1q"] + b["native_2q"]) <= (ref_b["native_1q"] + ref_b["native_2q"]):
            notes.append(b["circuit_id"])
    with open(qpy_path, "wb") as f:
        qpy.dump(circuits, f)
    C.log(LOG, {"step": "built", "reference": rid, "layout": layout, "circuits": len(circuits),
                "mutants": len(muts), "controls": len(ctls), "ref_native_2q": ref_b["native_2q"],
                "controls_without_extra_gates": notes})
    write_manifest()

C.log(LOG, {"step": "done", "circuits_total": len(build_rows)})

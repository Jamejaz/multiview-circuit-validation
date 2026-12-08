"""Find the input/output qubit encoding under which each ORIGINAL Muskit program reproduces its own published
specification exactly. Search space: input qubits = any k-subset, output qubits = any m-subset, each read with
either the higher qubit or the lower qubit as most significant. Non-input qubits start in |0>."""
import itertools, json, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
from muskit_common import *
res = {}
for prog, (d, orig, mdir, specf) in PROGRAMS.items():
    qc = load(MUSKIT / d / orig); n = qc.num_qubits; P = full_probs(qc)
    spec = read_spec(MUSKIT / d / specf)
    k = max(1, math.ceil(math.log2(max(spec) + 1))); m = max(1, math.ceil(math.log2(max(max(v) for v in spec.values()) + 1)))
    best = []
    for iq in itertools.combinations(range(n), k):
        for iord in (tuple(sorted(iq, reverse=True)), tuple(sorted(iq))):
            for oq in itertools.combinations(range(n), m):
                for oord in (tuple(sorted(oq, reverse=True)), tuple(sorted(oq))):
                    t = max(tvd(project(P[:, input_state(x, iord)], oord), spec[x]) for x in spec)
                    best.append((t, iord, oord))
    best.sort(key=lambda z: z[0])
    exact = [b for b in best if b[0] < 1e-9]
    res[prog] = {"n_qubits": n, "k_input": k, "m_output": m, "spec_inputs": len(spec),
                 "n_exact_encodings": len(exact), "best_max_tvd": best[0][0],
                 "best": [{"max_tvd": b[0], "input_qubits_msb_first": b[1], "output_qubits_msb_first": b[2]} for b in best[:6]]}
    print(prog, json.dumps(res[prog]["best"][:3]), "exact:", len(exact), flush=True)
json.dump(res, open(Path(__file__).parents[1] / "encoding_discovery.json", "w"), indent=2)

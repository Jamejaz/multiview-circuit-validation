"""For the mutants that QCEC labels not equivalent although their exact output on the all-zero input is identical:
does the output differ on another computational-basis input? All inputs for n <= 8, otherwise 64 random inputs
(numpy default_rng(20261027)), exact engine of step 03, observable as in the study."""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
H = Path(__file__).resolve().parents[1]; A = H.parents[1]; sys.path.insert(0, str(A / "03_exact_behavior")); sys.path.insert(0, str(A.parent))
from exact_engine import exact_distribution, tvd
from qiskit import QuantumCircuit
d = pd.read_csv(H / "qcec_labels_joined.csv")
s = d[(d.label == "not_equivalent") & (d.qubits <= 14) & (d.ideal_identical.astype(str) == "True")]
QB = A.parent / "data/QASMBench"; rng = np.random.default_rng(20261027); rows = []
def run(qc, x):
    c = qc.copy_empty_like()
    for i in range(qc.num_qubits):
        if (x >> i) & 1: c.x(i)
    c.compose(qc, inplace=True); return exact_distribution(c)[0]
for r in s.itertuples():
    ref = QuantumCircuit.from_qasm_file(str(QB / r.reference_path)); mut = QuantumCircuit.from_qasm_file(str(A / "01_mutant_regeneration/regenerated/qasm" / r.mutant_file))
    n = ref.num_qubits; xs = range(2 ** n) if n <= 8 else rng.choice(2 ** n, 64, replace=False)
    diff = next((int(x) for x in xs if x and tvd(run(ref, int(x)), run(mut, int(x))) > 1e-9), None)
    rows.append({"mutant_id": r.mutant_id, "operator": r.operator, "qubits": n, "first_differing_input": diff, "inputs_checked": "all" if n <= 8 else "64 random"})
o = pd.DataFrame(rows); o.to_csv(H / "other_inputs.csv", index=False)
res = {"n": len(o), "differs_on_another_input": int(o.first_differing_input.notna().sum()), "no_difference_found": int(o.first_differing_input.isna().sum()),
       "no_difference_all_inputs_checked": int((o.first_differing_input.isna() & (o.inputs_checked == "all")).sum()),
       "by_operator_differs": o[o.first_differing_input.notna()].operator.value_counts().to_dict()}
json.dump(res, open(H / "other_inputs.json", "w"), indent=2); print(json.dumps(res, indent=2))

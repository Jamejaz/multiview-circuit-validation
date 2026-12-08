"""Validation of the QCEC labels: 300 random 3-qubit circuits with mid-circuit measurement, reset and (half of them) unmeasured qubits, each with one inserted\ngate; QCEC label compared with the exact distributions for all 8 computational-basis inputs (exact engine, step 03)."""
import sys; import json; from pathlib import Path; H=Path(__file__).resolve().parents[1]; sys.path.insert(0,str(H/"scripts")); import run_qcec as R
from qiskit import QuantumCircuit
sys.path.insert(0,str(H.parents[1]/"03_exact_behavior"))
from exact_engine import exact_distribution, tvd
import numpy as np
from qiskit.circuit.library import XGate,HGate,ZGate,SGate
from qiskit.circuit import CircuitInstruction
def allin(qc):
    out=[]
    for x in range(2**qc.num_qubits):
        c=qc.copy_empty_like()
        for i in range(qc.num_qubits):
            if (x>>i)&1: c.x(i)
        c.compose(qc,inplace=True); out.append(exact_distribution(c)[0])
    return out
rng=np.random.default_rng(1); res={}; 
for t in range(300):
    a=QuantumCircuit(3,3)
    for k in range(6):
        g=rng.integers(0,6); q=int(rng.integers(0,3)); q2=int((q+1)%3)
        if g<4: [a.h,a.x,a.s,a.t][g](q)
        elif g==4: a.cx(q,q2)
        elif rng.random()<0.3: a.measure(q,int(rng.integers(0,3)))
        else: a.h(q)
    if rng.random()<0.15: a.reset(int(rng.integers(0,3)))
    if rng.random()<0.5: a.measure([0,1,2],[0,1,2])
    else: a.measure(0,0)          # partially measured circuits: the other qubits are read only by the final measure_all
    b=a.copy()
    pos=int(rng.integers(0,len(b.data)+1)); gate=[XGate(),HGate(),ZGate(),SGate()][int(rng.integers(0,4))]; q=int(rng.integers(0,3))
    b.data.insert(pos,CircuitInstruction(gate,[b.qubits[q]],[]))
    tr=max(tvd(p,r) for p,r in zip(allin(a),allin(b)))<1e-9
    lab=R.label(a,b,20); e=lab.get("equivalence",""); eq=("not" not in e) and ("equivalent" in e)
    k=(lab.get("method"), "unsound" if (eq and not tr) else "false_not_eq" if ((not eq) and tr) else "correct")
    res[k]=res.get(k,0)+1
print(res); json.dump({"tests":300,"seed":1,"counts":{f"{a}|{b}":v for (a,b),v in res.items()}}, open(H/"validation.json","w"), indent=2)

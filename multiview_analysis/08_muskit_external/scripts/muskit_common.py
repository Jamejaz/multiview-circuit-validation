"""Shared helpers for the independent Muskit reproduction (Step 08 (muskit))."""
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str([_p for _p in _pl.Path(__file__).resolve().parents if (_p / 'repo_paths.py').exists()][0]))
from repo_paths import REPO, ANALYSIS, DATA, ORIG, SRC_ORIG, EXTERNAL  # repository-relative locations
import re, math, sys, types, itertools
from pathlib import Path
import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import Operator

MUSKIT = Path(str(EXTERNAL / 'muskit' / "Experimental Data"))
CMP = Path(str(SRC_ORIG / 'muskit_metric_comparison.py'))
PROGRAMS = {"CE": ("CE", "CE_program.py", "Mutants", "CE_test_oracle.txt"),
            "IQFT": ("IQFT", "IQFT.py", "Mutants", "IQFT_test_oracle.txt"),
            "LittleBV": ("LittleBV", "LittleBV_program.py", "LittleBVMutants", "BV_test_oracle.txt"),
            "QRAM": ("QRAM", "QRAM_program.py", "AllMutants", "QR_test_oracle.txt")}
_cmp = None
def cmp_module():
    """The study's own Muskit loader (legacy-gate aliases, final-measurement removal), loaded unchanged."""
    global _cmp
    if _cmp is None:
        _cmp = types.ModuleType("muskit_cmp"); _cmp.__file__ = str(CMP)
        sys.modules["muskit_cmp"] = _cmp
        exec(compile(CMP.read_text(encoding="utf-8"), str(CMP), "exec"), _cmp.__dict__)
    return _cmp

def load(path):
    return cmp_module().load_circuit_from_python(Path(path))

PAIR = re.compile(r"^\((\d+),\s*(\d+)\):\s*([0-9.eE+-]+)")
def read_spec(path):
    spec = {}
    for line in open(path, encoding="utf-8-sig"):
        m = PAIR.match(line.strip())
        if m:
            spec.setdefault(int(m.group(1)), {})[int(m.group(2))] = float(m.group(3))
    return spec

def full_probs(qc):
    """probs[x, y] = P(all-qubit outcome y | computational-basis input x), little-endian integers.
    Muskit prepares input string s by X on q[n-z] for s[z-1]=='1', i.e. input integer x = int(s, 2)."""
    U = Operator(qc).data
    return np.abs(U) ** 2          # column x = input basis state, row y = output

def project(p_col, qubits_msb_first):
    """Marginal distribution of the value formed by the listed qubits (first = most significant)."""
    n = int(round(math.log2(len(p_col))))
    out = {}
    for y in np.nonzero(p_col > 1e-15)[0]:
        v = 0
        for q in qubits_msb_first:
            v = (v << 1) | ((int(y) >> q) & 1)
        out[v] = out.get(v, 0.0) + float(p_col[y])
    return out

def input_state(value, qubits_msb_first):
    x = 0
    for i, q in enumerate(reversed(qubits_msb_first)):
        if (value >> i) & 1:
            x |= 1 << q
    return x

def jsd(p, q):
    """Jensen-Shannon distance, base 2 (same quantity as scipy's jensenshannon), with the divergence clipped
    at 0 before the square root so that rounding cannot produce NaN."""
    keys = sorted(set(p) | set(q))
    a = np.array([p.get(k, 0.0) for k in keys]); b = np.array([q.get(k, 0.0) for k in keys])
    a = a / a.sum(); b = b / b.sum(); m = 0.5 * (a + b)
    def kl(x, y):
        nz = x > 0
        return float(np.sum(x[nz] * np.log2(x[nz] / y[nz])))
    return float(np.sqrt(max(0.0, 0.5 * kl(a, m) + 0.5 * kl(b, m))))

def tvd(p, q):
    return 0.5 * sum(abs(p.get(k, 0.0) - q.get(k, 0.0)) for k in set(p) | set(q))

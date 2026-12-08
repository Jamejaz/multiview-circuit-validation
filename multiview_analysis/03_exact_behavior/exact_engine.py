"""
Exact ideal output-distribution engine for Step 03 (exact behavior).

Computes the exact probability distribution over classical-register outcomes of a
circuit executed exactly as the study's OIS pipeline executes it:
    circuit.copy().measure_all(inplace=False)  followed by ideal, noiseless execution.

Built for the environment that produced the manuscript data (Qiskit 2.3.1), where
OpenQASM 2 `if` statements load as IfElseOp control-flow blocks.

Semantics handled exactly (no sampling):
  * unitary gates (matrix via qiskit.quantum_info.Operator, cached)
  * measurement: deferred analytically to the end when nothing later disturbs the
    qubit, reads the clbit, or re-writes it; otherwise exact measurement branching
  * reset: exact projective branching, then re-preparation of |0>
  * IfElseOp (and legacy .condition): evaluated per branch, bodies processed recursively
  * barrier / delay: no effect
Branches are unnormalised statevectors: branch probability = ||psi||^2.

Keys follow qiskit's counts format: classical registers in reverse creation order,
space separated, each written most-significant clbit first. Exact distributions are
therefore directly comparable with Aer counts and with the stored OIS computation.

Two observables:
  joint : all classical registers   (the observable OIS actually compared)
  meas  : the `meas` register added by measure_all only (final all-qubit readout)
"""
from __future__ import annotations
import numpy as np
from qiskit import QuantumCircuit
from qiskit.circuit import Clbit, ClassicalRegister
from qiskit.quantum_info import Operator

PRUNE = 1e-14

class UnsupportedInstruction(Exception):
    pass

_mat_cache: dict = {}

def _matrix(op):
    try:
        key = (op.name, tuple(float(p) for p in op.params), op.num_qubits)
    except Exception:
        key = None
    if key is not None and key in _mat_cache:
        return _mat_cache[key]
    try:
        U = Operator(op).data
    except Exception as e:
        raise UnsupportedInstruction(f"{op.name}: {e}")
    if key is not None:
        _mat_cache[key] = U
    return U

def apply_unitary(psi, U, qubits, n):
    """psi has shape (2,)*n; axis a corresponds to qubit n-1-a (little-endian)."""
    k = len(qubits)
    Ut = U.reshape([2] * (2 * k))
    ax = [n - 1 - qubits[k - 1 - i] for i in range(k)]
    res = np.tensordot(Ut, psi, axes=(list(range(k, 2 * k)), ax))
    return np.moveaxis(res, list(range(k)), ax)

def _project(psi, q, n, bit):
    out = psi.copy()
    sl = [slice(None)] * n; sl[n - 1 - q] = 1 - bit
    out[tuple(sl)] = 0
    return out

def _flip(psi, q, n):
    return np.flip(psi, axis=n - 1 - q).copy()

def _norm2(psi):
    return float(np.vdot(psi, psi).real)

def _cond_value(cond, cl, cmap_reg):
    """cond = (Clbit|ClassicalRegister, int); cmap_reg maps Clbit -> global clbit index."""
    if not (isinstance(cond, tuple) and len(cond) == 2):
        raise UnsupportedInstruction(f"non-tuple condition {cond!r}")
    tgt, val = cond
    if isinstance(tgt, Clbit):
        return cl[cmap_reg[tgt]] == int(val)
    if isinstance(tgt, ClassicalRegister):
        v = 0
        for i, b in enumerate(tgt):
            v |= cl[cmap_reg[b]] << i
        return v == int(val)
    raise UnsupportedInstruction(f"condition target {type(tgt)}")

def _cond_clbits(cond, cmap):
    tgt = cond[0]
    return {cmap[tgt]} if isinstance(tgt, Clbit) else {cmap[b] for b in tgt}

class _Ctx:
    def __init__(self, n, info):
        self.n = n; self.info = info

def _process(insts, qmap, cmap, branches, ctx, top_level_deferrable=None, deferred=None):
    """Process a list of CircuitInstruction. qmap/cmap map this scope's bits to global indices.
    top_level_deferrable: set of instruction positions (top level only) whose measure may be deferred."""
    n = ctx.n
    for pos, inst in enumerate(insts):
        op = inst.operation; name = op.name
        qs = [qmap[q] for q in inst.qubits]
        if name in ("barrier", "delay"):
            continue
        if name == "if_else":
            ctx.info["conditionals"] += 1
            cond = op.condition
            true_body, false_body = op.blocks[0], (op.blocks[1] if len(op.blocks) > 1 else None)
            t_br, f_br = [], []
            for b in branches:
                (t_br if _cond_value(cond, b[1], cmap_cond(inst, op, cmap, cond)) else f_br).append(b)
            def body_maps(body):
                bq = {bb: qmap[inst.qubits[i]] for i, bb in enumerate(body.qubits)}
                bc = {bb: cmap[inst.clbits[i]] for i, bb in enumerate(body.clbits)}
                return bq, bc
            if t_br:
                bq, bc = body_maps(true_body)
                t_br = _process(list(true_body.data), bq, bc, t_br, ctx)
            if f_br and false_body is not None:
                bq, bc = body_maps(false_body)
                f_br = _process(list(false_body.data), bq, bc, f_br, ctx)
            branches = t_br + f_br
        elif name == "measure":
            q = qs[0]; c = cmap[inst.clbits[0]]
            if top_level_deferrable is not None and pos in top_level_deferrable:
                deferred.append((q, c)); continue
            ctx.info["branch_measures"] += 1
            nb = []
            for psi, cl in branches:
                for bit in (0, 1):
                    pb = _project(psi, q, n, bit)
                    if _norm2(pb) > PRUNE:
                        cl2 = list(cl); cl2[c] = bit
                        nb.append((pb, tuple(cl2)))
            branches = nb
        elif name == "reset":
            ctx.info["resets"] += 1
            q = qs[0]; nb = []
            for psi, cl in branches:
                for bit in (0, 1):
                    pb = _project(psi, q, n, bit)
                    if _norm2(pb) > PRUNE:
                        nb.append((_flip(pb, q, n) if bit else pb, cl))
            branches = nb
        else:
            if inst.clbits:
                raise UnsupportedInstruction(f"{name} with clbits")
            legacy = getattr(op, "condition", None) if not hasattr(op, "blocks") else None
            U = _matrix(op)
            if legacy is not None:
                ctx.info["conditionals"] += 1
                branches = [(apply_unitary(psi, U, qs, n) if _cond_value(legacy, cl, cmap) else psi, cl)
                            for psi, cl in branches]
            else:
                branches = [(apply_unitary(psi, U, qs, n), cl) for psi, cl in branches]
        ctx.info["max_branches"] = max(ctx.info["max_branches"], len(branches))
    return branches

def cmap_cond(inst, op, cmap, cond):
    # condition bits are outer-scope bits already present in cmap
    return cmap

def _dfs(insts, i, psi, cl, qmap, cmap, ctx, deferrable, deferred_set, emit):
    """Depth-first variant of _process: identical semantics, memory O(branch depth x state) instead of
    O(number of live branches x state). Continues from instruction i of `insts` with one branch."""
    n = ctx.n
    L = len(insts)
    while i < L:
        inst = insts[i]; op = inst.operation; name = op.name
        qs = [qmap[q] for q in inst.qubits]
        if name in ("barrier", "delay"):
            i += 1; continue
        if name == "if_else":
            ctx.info["conditionals"] += 1
            cond = op.condition
            body = op.blocks[0] if _cond_value(cond, cl, cmap) else (op.blocks[1] if len(op.blocks) > 1 else None)
            if body is not None:
                bq = {bb: qmap[inst.qubits[k]] for k, bb in enumerate(body.qubits)}
                bc = {bb: cmap[inst.clbits[k]] for k, bb in enumerate(body.clbits)}
                outs = []
                _dfs(list(body.data), 0, psi, cl, bq, bc, ctx, None, None, lambda p_, c_: outs.append((p_, c_)))
                for p_, c_ in outs:
                    _dfs(insts, i + 1, p_, c_, qmap, cmap, ctx, deferrable, deferred_set, emit)
                return
            i += 1; continue
        if name == "measure":
            q = qs[0]; c = cmap[inst.clbits[0]]
            if deferrable is not None and i in deferrable:
                i += 1; continue
            ctx.info["branch_measures"] += 1
            for bit in (0, 1):
                pb = _project(psi, q, n, bit)
                if _norm2(pb) > PRUNE:
                    cl2 = list(cl); cl2[c] = bit
                    _dfs(insts, i + 1, pb, tuple(cl2), qmap, cmap, ctx, deferrable, deferred_set, emit)
            return
        if name == "reset":
            ctx.info["resets"] += 1
            q = qs[0]
            for bit in (0, 1):
                pb = _project(psi, q, n, bit)
                if _norm2(pb) > PRUNE:
                    _dfs(insts, i + 1, _flip(pb, q, n) if bit else pb, cl, qmap, cmap, ctx, deferrable, deferred_set, emit)
            return
        if inst.clbits:
            raise UnsupportedInstruction(f"{name} with clbits")
        legacy = getattr(op, "condition", None) if not hasattr(op, "blocks") else None
        U = _matrix(op)
        if legacy is not None:
            ctx.info["conditionals"] += 1
            if _cond_value(legacy, cl, cmap):
                psi = apply_unitary(psi, U, qs, n)
        else:
            psi = apply_unitary(psi, U, qs, n)
        i += 1
    emit(psi, cl)

OTHER = "__OTHER__"

def exact_distribution(circ: QuantumCircuit, add_measure_all: bool = True, mode: str = "auto", restrict_to=None):
    """Return (joint_dist, meas_dist, info). Distributions are dicts key -> probability.
    mode: 'bfs' (all live branches held in memory), 'dfs' (depth-first, low memory), or 'auto'
    (dfs when the circuit has >= 11 qubits and any non-deferrable measurement or reset).
    restrict_to: optional set of joint keys (e.g. the reference support). Joint probability outside the set is
    pooled in the single key OTHER. When the other distribution has no mass outside the set, JSD and TVD computed
    with the pooled key are identical to those of the full distributions (the pooled mass contributes q*1 bit to the
    divergence and q/2 to the TVD whether split or not). The meas marginal is always accumulated in full."""
    qc = circ.copy().measure_all(inplace=False) if add_measure_all else circ.copy()
    n = qc.num_qubits
    qmap = {q: i for i, q in enumerate(qc.qubits)}
    cmap = {c: i for i, c in enumerate(qc.clbits)}
    data = list(qc.data); L = len(data)

    # deferral analysis on the top level (conservative)
    # A measure(q->c) at position i is deferred iff after i:
    #   no non-measure/non-barrier instruction touches q,
    #   no conditional reads c (IfElseOp condition or legacy condition),
    #   no instruction other than a later deferred-compatible measure writes c.
    touch_after = [set() for _ in range(L + 1)]
    read_after = [set() for _ in range(L + 1)]
    write_after = [set() for _ in range(L + 1)]
    for i in range(L - 1, -1, -1):
        t = set(touch_after[i + 1]); r = set(read_after[i + 1]); w = set(write_after[i + 1])
        inst = data[i]; op = inst.operation; name = op.name
        if name not in ("measure", "barrier", "delay"):
            t |= {qmap[q] for q in inst.qubits}
            if inst.clbits:
                w |= {cmap[c] for c in inst.clbits}
        cond = getattr(op, "condition", None)
        if cond is not None:
            if not (isinstance(cond, tuple) and len(cond) == 2):
                raise UnsupportedInstruction(f"non-tuple condition {cond!r}")
            r |= _cond_clbits(cond, cmap)
        touch_after[i] = t; read_after[i] = r; write_after[i] = w
    deferrable = set()
    for i, inst in enumerate(data):
        if inst.operation.name == "measure" and getattr(inst.operation, "condition", None) is None:
            q = qmap[inst.qubits[0]]; c = cmap[inst.clbits[0]]
            if q not in touch_after[i + 1] and c not in read_after[i + 1] and c not in write_after[i + 1]:
                deferrable.add(i)
    # Revision fix (11_revision_checks/exact_engine_fix): a measurement may be deferred only if every LATER measurement
    # into the same clbit is deferred as well; otherwise the later, branching write would be overwritten at the end.
    # No circuit of the study contains this pattern (affected_circuits.csv), so no stored result changes.
    for i in sorted(deferrable, reverse=True):
        c = cmap[data[i].clbits[0]]
        if any(data[j].operation.name == "measure" and cmap[data[j].clbits[0]] == c and j not in deferrable
               for j in range(i + 1, L)):
            deferrable.discard(i)
    info = {"n_qubits": n, "n_clbits": qc.num_clbits, "branch_measures": 0, "resets": 0,
            "conditionals": 0, "max_branches": 1, "deferred_measures": len(deferrable)}
    ctx = _Ctx(n, info)
    psi0 = np.zeros([2] * n, dtype=complex); psi0[(0,) * n] = 1.0
    deferred = [(qmap[data[i].qubits[0]], cmap[data[i].clbits[0]]) for i in sorted(deferrable)]
    nondef = any((d.operation.name == "measure" and i not in deferrable) or d.operation.name in ("reset", "if_else")
                 for i, d in enumerate(data))
    if mode == "auto":
        mode = "dfs" if (n >= 11 and nondef) else "bfs"
    info["mode"] = mode
    joint = {}; meas_acc = {}
    def accumulate(psi, cl):
        probs = (np.abs(psi) ** 2).reshape(-1)
        nz = np.nonzero(probs > 1e-16)[0]
        if nz.size == 0:
            return
        vals = np.tile(np.array(cl, dtype=np.int64), (nz.size, 1))
        for q, c in deferred:                     # program order: later writes win
            vals[:, c] = (nz >> q) & 1
        for k, p in zip(_keys(vals, qc), probs[nz]):
            p = float(p)
            if add_measure_all:
                mk = k.split(" ")[0]; meas_acc[mk] = meas_acc.get(mk, 0.0) + p
            if restrict_to is not None and k not in restrict_to:
                k = OTHER
            joint[k] = joint.get(k, 0.0) + p
    if mode == "dfs":
        import sys as _sys
        _sys.setrecursionlimit(max(_sys.getrecursionlimit(), 100000))
        _dfs(data, 0, psi0, tuple([0] * qc.num_clbits), qmap, cmap, ctx, deferrable, None, accumulate)
    else:
        _deferred_unused = []
        branches = _process(data, qmap, cmap, [(psi0, tuple([0] * qc.num_clbits))], ctx,
                            top_level_deferrable=deferrable, deferred=_deferred_unused)
        for psi, cl in branches:
            accumulate(psi, cl)
    tot = sum(joint.values())
    info["norm_before_renorm"] = tot
    joint = {k: v / tot for k, v in joint.items()}
    meas = {k: v / tot for k, v in meas_acc.items()}
    return joint, meas, info

def _keys(vals, qc):
    cidx = {c: i for i, c in enumerate(qc.clbits)}
    parts = []
    for reg in reversed(qc.cregs):
        parts.append(vals[:, [cidx[b] for b in reversed(list(reg))]])
    return [" ".join("".join(map(str, p[r])) for p in parts) for r in range(vals.shape[0])]

def jsd_base2(p, q):
    """Jensen-Shannon DISTANCE, base 2 (identical quantity to scipy.spatial.distance.jensenshannon(.., base=2),
    which the study's OIS uses). The divergence is clipped at 0 before the square root: scipy can return NaN when
    rounding makes the divergence of two identical distributions slightly negative (see BUG-C1)."""
    keys = sorted(set(p) | set(q))
    a = np.array([p.get(k, 0.0) for k in keys]); b = np.array([q.get(k, 0.0) for k in keys])
    a = a / a.sum(); b = b / b.sum(); m = 0.5 * (a + b)
    def kl(x):
        nz = x > 0
        return float(np.sum(x[nz] * np.log2(x[nz] / m[nz])))
    return float(np.sqrt(max(0.0, 0.5 * kl(a) + 0.5 * kl(b))))

def tvd(p, q):
    return 0.5 * float(sum(abs(p.get(k, 0.0) - q.get(k, 0.0)) for k in set(p) | set(q)))

def entropy_bits(p):
    v = np.array([x for x in p.values() if x > 0])
    return float(-(v * np.log2(v)).sum())

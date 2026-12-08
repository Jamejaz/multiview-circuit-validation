"""Figure and LaTeX table for RQ5 from results/combined_S1_S2.csv (no QPU time).

python scripts/05_figure.py
"""
import csv, json, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import q50_common as C

R = list(csv.DictReader(open(os.path.join(C.RESULTS, "combined_S1_S2.csv"))))
rng = np.random.default_rng(5)
B = 5000

def boot(sub, key="det_both"):
    by = {}
    for r in sub:
        by.setdefault(r["reference"], []).append(int(r[key]))
    ids = list(by); k = sum(int(r[key]) for r in sub); n = len(sub)
    v = []
    for _ in range(B):
        pick = rng.choice(ids, len(ids)); x = [d for i in pick for d in by[i]]
        v.append(np.mean(x))
    return k, n, 100 * k / n, 100 * np.quantile(v, 0.025), 100 * np.quantile(v, 0.975)

def rank(x):
    x = np.asarray(x, float); o = np.argsort(x, kind="mergesort"); r = np.empty(len(x)); xs = x[o]; i = 0
    while i < len(x):
        j = i
        while j + 1 < len(x) and xs[j + 1] == xs[i]:
            j += 1
        r[o[i:j + 1]] = 0.5 * (i + j) + 1; i = j + 1
    return r

def auc(p, n):
    p, n = np.asarray(p, float), np.asarray(n, float)
    if not len(p) or not len(n):
        return np.nan
    r = rank(np.concatenate([p, n]))
    return (r[:len(p)].sum() - len(p) * (len(p) + 1) / 2) / (len(p) * len(n))

mut = [r for r in R if r["kind"] == "mutant"]; ctl = [r for r in R if r["kind"] == "control"]
chg = [r for r in mut if r["ideal_changed"] == "1"]
eq = [r for r in R if r["ideal_identical"] == "1"]
groups = [
    ("Ideal output changed", None),
    ("All single-change mutants", chg),
    ("Missed by SIS and CISS", [r for r in chg if r["missed_SIS_CISS"] == "1"]),
    ("Gate substitution", [r for r in chg if r["operator"] == "gate_substitution"]),
    ("Ideal output unchanged", None),
    ("One-qubit pairs", [r for r in ctl if r["control_type"] in ("XX_identity", "HH_identity", "S_Sdg_identity")]),
    ("$CX\\cdot CX$ pairs", [r for r in ctl if r["control_type"] == "CX_CX_identity"]),
    ("SWAP$\\cdot$SWAP pairs", [r for r in ctl if r["control_type"] == "SWAP_SWAP_identity"]),
    ("Mutants", [r for r in mut if r["ideal_identical"] == "1"]),
]
stats = {}
for name, sub in groups:
    if sub is not None:
        s1 = boot(sub, "det_S1"); s2 = boot(sub, "det_S2"); b = boot(sub)
        stats[name] = (len(sub), s1, s2, b)

# LaTeX table
L = ["\\begin{table}[t]", "\\centering",
     "\\caption{Circuits detected on VTT Q50 (\\%). Both: detected in both sessions, with 95\\% intervals from resampling reference circuits.}",
     "\\label{tab:hardware}", "\\small", "\\begin{tabular}{@{}lrrrr@{}}", "\\toprule",
     "Group & $n$ & S1 & S2 & Both \\\\", "\\midrule"]
for name, sub in groups:
    if sub is None:
        L.append(f"\\multicolumn{{5}}{{@{{}}l}}{{\\emph{{{name}}}}} \\\\"); continue
    n, s1, s2, b = stats[name]
    L.append(f"\\quad {name} & {n} & {s1[2]:.1f} & {s2[2]:.1f} & {b[2]:.1f} [{b[3]:.1f}, {b[4]:.1f}] \\\\")
L += ["\\bottomrule", "\\end{tabular}", "\\end{table}"]
open(os.path.join(C.RESULTS, "table_hardware.tex"), "w").write("\n".join(L) + "\n")

# dose-response: |change in native CZ count| among circuits with unchanged ideal output
bins = [("0", lambda d: d == 0), ("1–3", lambda d: 1 <= d <= 3), ("4–6", lambda d: 4 <= d <= 6), ("7+", lambda d: d >= 7)]
dose = []
for lab, f in bins:
    sub = [r for r in eq if f(abs(int(r["d2q"])))]
    dose.append((lab, boot(sub)))

# AUC of predictors for "detected in both" among unchanged-output circuits
SIM = {}
_sp = os.path.join(C.RESULTS, "simulated_sessions.csv")
if os.path.exists(_sp):
    SIM = {r["circuit_id"]: r["sim_both"] for r in csv.DictReader(open(_sp))}
NAT = {}
_np = os.path.join(C.RESULTS, "S1", "native_scores.csv")
if os.path.exists(_np):
    NAT = {r["circuit_id"]: r for r in csv.DictReader(open(_np))}
by = {}
for r in eq:
    by.setdefault(r["reference"], [])
    by[r["reference"]].append(r)
ids = list(by)

def auc_ci(f):
    a0 = auc([f(r) for r in eq if r["det_both"] == "1"], [f(r) for r in eq if r["det_both"] == "0"])
    v = []
    for _ in range(2000):
        pick = rng.choice(ids, len(ids)); s = [x for i in pick for x in by[i]]
        v.append(auc([f(r) for r in s if r["det_both"] == "1"], [f(r) for r in s if r["det_both"] == "0"]))
    return a0, np.nanquantile(v, 0.025), np.nanquantile(v, 0.975)

# rows: (label, source-circuit AUC, executed-circuit AUC)
rows_c = [("|Δ native CZ|", auc_ci(lambda r: abs(float(r["d2q"]))), None),
          ("|Δ native 1q|", auc_ci(lambda r: abs(float(r["d1q"]))), None)]
for m in ("SIS", "CISS", "GSS", "EJS", "GES", "GED"):
    src = None if m == "GED" else auc_ci(lambda r, m=m: 1 - float(r[m]))
    nat = auc_ci(lambda r, m=m: 1 - float(NAT[r["circuit_id"]]["native_" + m])) if NAT else None
    rows_c.append((m, src, nat))
json.dump([(l, s, n) for l, s, n in rows_c], open(os.path.join(C.RESULTS, "auc_unchanged_ideal.json"), "w"), indent=1, default=float)

INK, INK2, C1, C2 = "#0b0b0b", "#52514e", "#2a78d6", "#eb6834"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.linewidth": 0.6})
from matplotlib.patches import Patch
fig, axs = plt.subplots(1, 3, figsize=(7.2, 3.35), gridspec_kw={"width_ratios": [1.25, 0.9, 1.05]})
TITLE = dict(fontsize=8.5, color=INK, loc="left", pad=6)

# (a) detection by mutation operator
ax = axs[0]
OPS = [("gate_deletion_1q", "Single-qubit deletion"), ("gate_deletion_2q", "Two-qubit deletion"), ("gate_insertion", "Gate insertion"),
       ("gate_substitution", "Gate substitution"), ("gate_reorder", "Gate reordering"), ("qubit_swap", "Qubit swap"),
       ("trojan_NOT", "Trojan-NOT"), ("trojan_H", "Trojan-H")]
ys = np.arange(len(OPS))[::-1].astype(float)
for y, (op, lab) in zip(ys, OPS):
    ch = [r for r in mut if r["operator"] == op and r["ideal_changed"] == "1"]
    un = [r for r in mut if r["operator"] == op and r["ideal_identical"] == "1"]
    pc = 100 * np.mean([int(r["det_both"]) for r in ch]); pu = 100 * np.mean([int(r["det_both"]) for r in un])
    ax.barh(y + 0.19, pc, 0.36, color=C1, zorder=2)
    ax.barh(y - 0.19, pu, 0.36, color=C2, zorder=2)
ax.set_yticks(ys); ax.set_yticklabels([o[1] for o in OPS], fontsize=7.5)
ax.set_xlim(0, 100); ax.set_xticks([0, 50, 100]); ax.set_xlabel("Detected on Q50 (%)", fontsize=8)
ax.legend(handles=[Patch(color=C1, label="ideal output changed"), Patch(color=C2, label="ideal output unchanged")],
          frameon=False, fontsize=7, loc="upper left", bbox_to_anchor=(-0.62, -0.17), ncol=2, handlelength=1.0, columnspacing=0.8)
ax.set_title("(a) Detection by mutation operator", **TITLE)
ax.grid(axis="x", color="#e6e6e2", lw=0.5, zorder=0)

# (b) unchanged ideal output: detection by change in native CZ count
ax = axs[1]
xs = np.arange(len(dose))
for xi, (lab, (k, n, p, lo, hi)) in zip(xs, dose):
    ax.bar(xi, p, 0.62, color=C2, zorder=2); ax.vlines(xi, lo, hi, color=INK2, lw=1.0, zorder=3)
    ax.text(xi, hi + 2, f"{p:.0f}%", ha="center", va="bottom", fontsize=7, color=INK)
    if p > 20:
        ax.text(xi, 2, f"n={n}", ha="center", va="bottom", fontsize=6, color="white", rotation=90, zorder=4)
    else:
        ax.text(xi + 0.42, 2, f"n={n}", ha="center", va="bottom", fontsize=6, color=INK2, rotation=90, zorder=4)
ax.set_xticks(xs); ax.set_xticklabels([d[0] for d in dose], fontsize=7.5)
ax.set_xlabel("Native CZ gates added or removed", fontsize=8); ax.set_ylim(0, 110); ax.set_yticks([0, 50, 100])
ax.set_ylabel("Detected on Q50 (%)", fontsize=8)
ax.set_title("(b) Unchanged ideal output", **TITLE)
ax.grid(axis="y", color="#e6e6e2", lw=0.5, zorder=0)

# (c) which quantity predicts hardware visibility (AUC, 0.5 = chance)
ax = axs[2]
C3 = "#9bc0ee"
order = [r for r in rows_c if r[0].startswith("|")] + [r for r in rows_c if not r[0].startswith("|")]
names_c = {"|Δ native CZ|": "CZ-count change", "|Δ native 1q|": "1q-count change"}
ys2 = np.arange(len(order))[::-1].astype(float)
ys2[:2] += 0.6
for y, (lab, src, nat) in zip(ys2, order):
    if lab.startswith("|"):
        a0, lo, hi = src
        ax.hlines(y, lo, hi, color=INK2, lw=1.0, zorder=2); ax.plot(a0, y, "o", ms=5.5, color=C2, mec="white", mew=0.6, zorder=3)
        continue
    if src is not None:
        a0, lo, hi = src
        ax.hlines(y + 0.17, lo, hi, color=INK2, lw=0.8, zorder=2)
        ax.plot(a0, y + 0.17, "o", ms=5, color="white", mec=C1, mew=1.2, zorder=3)
    if nat is not None:
        a0, lo, hi = nat
        ax.hlines(y - 0.17, lo, hi, color=INK2, lw=0.8, zorder=2)
        ax.plot(a0, y - 0.17, "o", ms=5, color=C1, mec="white", mew=0.6, zorder=3)
ax.axvline(0.5, color=INK2, lw=0.6, ls=(0, (3, 2)))
ax.text(0.5, ys2[0] + 0.9, "chance", ha="center", va="bottom", fontsize=6.5, color=INK2)
ax.set_yticks(ys2); ax.set_yticklabels([names_c.get(r[0], r[0]) for r in order], fontsize=7.5)
ax.set_ylim(ys2[-1] - 0.7, ys2[0] + 1.6)
ax.set_xlim(0.35, 0.95); ax.set_xticks([0.4, 0.6, 0.8]); ax.set_xlabel("AUC", fontsize=8)
ax.plot([], [], "o", color=C2, ms=5, label="gate-count change")
ax.plot([], [], "o", color="white", mec=C1, mew=1.2, ms=5, label="similarity, source circuits")
ax.plot([], [], "o", color=C1, ms=5, label="similarity, compiled circuits")
ax.legend(frameon=False, fontsize=6.5, loc="upper left", bbox_to_anchor=(-0.55, -0.17), ncol=1, handletextpad=0.2, labelspacing=0.2)
ax.set_title("(c) Predictors", **TITLE)
ax.grid(axis="x", color="#e6e6e2", lw=0.5, zorder=0)
for a in axs:
    a.tick_params(labelsize=7.5)
fig.tight_layout(w_pad=1.0)
fig.savefig(os.path.join(C.RESULTS, "fig_hardware.pdf")); fig.savefig(os.path.join(C.RESULTS, "fig_hardware.png"), dpi=200)
print("\n".join(L))
print(dose)

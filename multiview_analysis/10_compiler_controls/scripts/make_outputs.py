#!/usr/bin/env python3
"""Tables, figure and the number file for the compiler-derived control extension (reads full/analysis only)."""
import json
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

H = Path(__file__).resolve().parents[1]; AN = H / "full/analysis"; OUT = H / "manuscript"; (OUT / "tables").mkdir(parents=True, exist_ok=True)
M = ["SIS", "CISS", "GSS", "EJS", "GES", "GED"]
d = pd.read_csv(H / "full/cases.csv", low_memory=False)
for c in ["representation_changed", "observationally_equivalent_1e_8", "behavior_change_0_95"]:
    d[c] = d[c].astype(str) == "True"
errs = json.load(open(H / "full/errors.json"))
auc = pd.read_csv(AN / "auc.csv"); cal = pd.read_csv(AN / "calibrated_operating_points.csv")
op = pd.read_csv(AN / "original_operating_point.csv"); cost = pd.read_csv(AN / "costs.csv").set_index("transform")
TF = ["optimize_1", "optimize_3", "basis_translate", "line_route_1"]
TFN = {"optimize_1": "Optimization level 1", "optimize_3": "Optimization level 3", "basis_translate": "Basis translation",
       "line_route_1": "Line routing"}
N = {}

# composition per transform
cb = d[d.case_type == "compiler_benign_cross_stage"]; sa = d[d.case_type == "compiler_benign_stage_aligned"]
cm = d[d.case_type == "compiled_mutant_cross_stage"]
ex = pd.Series([e.get("transform") for e in errs]).value_counts()
rows = []
for tf in TF:
    c = cb[cb["transform"] == tf]; s = sa[sa["transform"] == tf]; m = cm[cm["transform"] == tf]
    r = {"tf": tf, "controls": len(c), "changed": int(c.representation_changed.sum()), "unchanged": int((~c.representation_changed).sum()),
         "seed_pairs_differ": int(s.representation_changed.sum()), "seed_pairs": len(s), "compiled_mutants": len(m),
         "excluded_mutants": int(ex.get(tf, 0)), "compile_ms": cost.loc[tf, "median_compile_ms_reference"],
         "ops_ratio": cost.loc[tf, "median_ops_ratio_compiled_to_reference"]}
    for k in M:
        r[k] = 100 * (c[f"score_{k}"] < .95).mean()
    rows.append(r)
comp = pd.DataFrame(rows); comp.to_csv(OUT / "tables/compiler_controls_by_transform.csv", index=False)
N["controls_total"] = len(cb); N["controls_changed"] = int(cb.representation_changed.sum())
N["controls_output_preserved_all"] = bool(cb.observationally_equivalent_1e_8.all()); N["controls_max_tv"] = float(cb.tv_exact.max())
N["seed_pairs_total"] = len(sa); N["seed_pairs_differ"] = int(sa.representation_changed.sum())
N["seed_pairs_differ_algorithms"] = int(sa[sa.representation_changed].algorithm_id.nunique())
N["compiled_mutants_scored_cross_stage"] = len(cm); N["compiled_mutants_excluded"] = len(errs)
N["excluded_tv_range"] = [min(e["tv"] for e in errs), max(e["tv"] for e in errs)] if errs else None
N["excluded_mutants_distinct"] = len({e["mutant_id"] for e in errs}); N["excluded_references"] = len({e["circuit_id"] for e in errs})
N["references"] = int(d.circuit_id.nunique()); N["algorithms"] = int(d.algorithm_id.nunique())
N["mutants"] = int((d.case_type == "original_mutant").sum()); N["mutants_behavior_changing"] = int(((d.case_type == "original_mutant") & d.behavior_change_0_95).sum())
N["behavior_changing_compiled_cross"] = int((cm.behavior_change_0_95).sum())
N["by_transform"] = comp.round(4).to_dict(orient="records")

L = [r"\begin{table}[!ht]", r"\centering",
     r"\caption{Compiler-derived controls by transformation ($76$ references, transpiler seeds 0 and 17). Changed: control whose operation list differs from the reference. Seed pairs: compilations with seeds 0 and 17 that differ. Flag rates (\%) at the 0.95 threshold over all controls of the transformation.}",
     r"\label{tab:compiler_controls}", r"\small", r"\setlength{\tabcolsep}{3.5pt}",
     r"\begin{tabular}{@{}lrrrrrrrrr@{}}", r"\toprule",
     r"Transformation & Controls & Changed & Seed pairs & SIS & CISS & GSS & EJS & GES & GED \\", r"\midrule"]
for r in rows:
    L.append(f"{TFN[r['tf']]} & {r['controls']} & {r['changed']} & {r['seed_pairs_differ']}/{r['seed_pairs']} & " +
             " & ".join(f"{r[k]:.1f}" for k in M) + r" \\")
allr = {k: 100 * (cb[f"score_{k}"] < .95).mean() for k in M}
L += [r"\midrule", f"All & {len(cb)} & {N['controls_changed']} & {N['seed_pairs_differ']}/{N['seed_pairs_total']} & " +
      " & ".join(f"{allr[k]:.1f}" for k in M) + r" \\"]
cp_flag = {"SIS": 46.58, "CISS": 98.33, "GSS": 45.4, "EJS": 16.1, "GES": 47.37, "GED": 29.74}  # Table 10 of the manuscript (complete-circuit controls)
L += [r"Cancelling pairs (Table~\ref{tab:metric_comparison}) & 1,140 & 1,140 & n/a & " + " & ".join(f"{cp_flag[k]:.1f}" for k in M) + r" \\",
      r"\bottomrule", r"\end{tabular}", r"\end{table}"]
(OUT / "tables/compiler_controls.tex").write_text("\n".join(L) + "\n")
N["flag_0_95_all_controls"] = {k: round(v, 2) for k, v in allr.items()}

# comparison table: three control sources
def g(df, **kw):
    q = df
    for k, v in kw.items():
        q = q[q[k] == v]
    return q
SRC = [("reference_cancelling_pairs", "none", "ALL", "Cancelling pairs"), ("cross_stage", "ALL", "ALL", "Compiler, cross-stage"),
       ("stage_aligned", "ALL", "ALL", "Compiler, stage-aligned (routing)")]
rows = []
for cmp_, auc_tf, cal_tf, lab in SRC:
    for k in M:
        a = g(auc, comparison=cmp_, transform=auc_tf, metric=k).iloc[0]
        r = {"source": lab, "metric": k, "auc": a.auc, "auc_lo": a.auc_ci_lo, "auc_hi": a.auc_ci_hi}
        for al in (0.05, 0.10):
            c = g(cal, comparison=cmp_, transform=cal_tf, metric=k, target_flag_rate=al).iloc[0]
            r[f"sens_{al}"] = 100 * c.sensitivity_median; r[f"ach_{al}"] = 100 * c.achieved_control_flag_rate_median
            r[f"sens_{al}_lo"] = 100 * c.sensitivity_q025; r[f"sens_{al}_hi"] = 100 * c.sensitivity_q975
            r[f"ach_mean_{al}"] = 100 * c.achieved_control_flag_rate
        if cmp_ != "reference_cancelling_pairs":
            o = g(op, comparison=cmp_, transform="ALL", metric=k).iloc[0]
            r["ctrl_0_95"] = 100 * (o.control_flag_rate_0_95 if cmp_ == "cross_stage" else o.control_flag_rate_0_95_repr_changed)
            r["sens_0_95"] = 100 * o.sensitivity_0_95
        rows.append(r)
T = pd.DataFrame(rows); T.to_csv(OUT / "tables/compiler_matched.csv", index=False)
N["comparison"] = T.round(4).to_dict(orient="records")
L = [r"\begin{table*}[!ht]", r"\centering",
     r"\caption{Pre-execution measures with three sources of behavior-preserving controls (76 references, 39 algorithms). Cancelling pairs: Section~\ref{sec:semantics-preserving}, with mutants of the same references. Cross-stage: reference against compiled control or compiled mutant. Stage-aligned: compiled reference against compiled mutant under the same configuration and seed; controls are the 54 routing seed pairs that differ. AUC with 95\% interval from resampling algorithms. Matched: median sensitivity (\%) to behavior-changing mutants over 500 calibration splits, with the median achieved control flag rate in parentheses.}",
     r"\label{tab:compiler_matched}", r"\small", r"\setlength{\tabcolsep}{4pt}",
     r"\begin{tabular}{@{}llrrr@{}}", r"\toprule",
     r"Controls & Measure & \multicolumn{1}{c}{AUC [95\% CI]} & \multicolumn{1}{c}{Matched 5\%} & \multicolumn{1}{c}{Matched 10\%} \\", r"\midrule"]
for i, (cmp_, _, _, lab) in enumerate(SRC):
    sub = T[T.source == lab]
    for j, (_, r) in enumerate(sub.iterrows()):
        L.append(f"{lab if j == 0 else ''} & {r['metric']} & {r['auc']:.3f} [{r['auc_lo']:.3f}, {r['auc_hi']:.3f}] & "
                 f"{r['sens_0.05']:.1f} ({r['ach_0.05']:.1f}) & {r['sens_0.1']:.1f} ({r['ach_0.1']:.1f}) \\\\")
    if i < len(SRC) - 1:
        L.append(r"\midrule")
L += [r"\bottomrule", r"\end{tabular}", r"\end{table*}"]
(OUT / "tables/compiler_matched.tex").write_text("\n".join(L) + "\n")

# figure
INK, INK2, C1, C2 = "#0b0b0b", "#52514e", "#2a78d6", "#eb6834"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6})
fig, axs = plt.subplots(1, 3, figsize=(7.2, 3.1), sharey=True)
x = np.arange(len(M))
for ax, (cmp_, _, _, lab) in zip(axs, SRC):
    sub = T[T.source == lab].set_index("metric").loc[M]
    ax.bar(x, sub["sens_0.1"], 0.62, color=C1, label="Sensitivity", zorder=2)
    ax.vlines(x, sub["sens_0.1_lo"], sub["sens_0.1_hi"], color=INK2, lw=1.0, zorder=3)
    ax.plot(x, sub["ach_0.1"], "D", ms=6, color=C2, mec="white", mew=0.6, label="Achieved control flag rate", zorder=4)
    ax.axhline(10, color=INK2, lw=0.5, ls=(0, (3, 2)), zorder=1)
    ax.set_xticks(x); ax.set_xticklabels(M, fontsize=9, rotation=45, ha="right", rotation_mode="anchor"); ax.tick_params(axis="y", labelsize=9)
    ax.set_title({"Cancelling pairs": "Cancelling pairs", "Compiler, cross-stage": "Compiler, cross-stage", "Compiler, stage-aligned (routing)": "Compiler, stage-aligned\n(routing)"}[lab], fontsize=10, color=INK)
    ax.set_ylim(0, 100); ax.grid(axis="y", color="#e6e6e2", lw=0.5, zorder=0)
axs[0].set_ylabel("Percentage (%)", fontsize=10)
fig.legend(*axs[0].get_legend_handles_labels(), frameon=False, fontsize=9.5, loc="lower center", ncol=2, bbox_to_anchor=(0.5, -0.01))
fig.tight_layout(rect=(0, 0.08, 1, 1))
fig.savefig(OUT / "fig_compiler_matched.pdf"); fig.savefig(OUT / "fig_compiler_matched.png", dpi=200)
json.dump(N, open(OUT / "numbers_compiler_controls.json", "w"), indent=1, default=float)
print(T[["source", "metric", "auc", "sens_0.05", "ach_0.05", "sens_0.1", "ach_0.1", "ctrl_0_95", "sens_0_95"]].round(1).to_string(index=False))
print(comp.round(1).to_string(index=False))

# short captions, details as a note below each table (house style)
import re
NOTES = {
    "compiler_controls.tex": (r"Flag Rates on Compiler-Derived Controls (\%, $\tau=0.95$)",
        r"Controls: compiled references, two transpiler seeds (0 and 17) for each of the 76 references. Changed: the compiled circuit differs from its reference. Seed pairs: seed-0 and seed-17 compilations that differ. Flag rates are computed over all controls of a transformation."),
    "compiler_matched.tex": (r"Pre-Execution Measures With Cancelling-Pair and Compiler-Derived Controls",
        r"76 references, 39 algorithms. Cancelling pairs: controls of Section~\ref{sec:semantics-preserving}, with mutants of the same references. Cross-stage: reference compared with a compiled control or compiled mutant. Stage-aligned: compiled reference compared with the compiled mutant under the same configuration and seed; controls are the 54 routing seed pairs that differ. AUC: behavior-changing mutants against controls, with 95\% interval from resampling algorithms. Matched: median sensitivity (\%) over 500 calibration splits at a 5\% or 10\% target control flag rate, with the median achieved control flag rate in parentheses."),
}
for fn, (cap, note) in NOTES.items():
    f = OUT / "tables" / fn; t = f.read_text()
    t = re.sub(r"\\caption\{.*?\}\n\\label", lambda _: "\\caption{" + cap + "}\n\\label", t, flags=re.S)
    t = t.replace("\\end{tabular}\n", "\\end{tabular}\n\n\\vspace{2pt}\n{\\footnotesize\\raggedright " + note + "\\par}\n")
    f.write_text(t)

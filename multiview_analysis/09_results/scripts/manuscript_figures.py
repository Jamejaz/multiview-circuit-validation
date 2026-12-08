"""Manuscript figures (vector PDF) generated only from frozen analysis data.
Palette: categorical slots 1-3 of the validated reference palette (blue, orange, aqua) for SIS, CISS, OIS;
other metrics in neutral gray; text in ink colours, never series colours."""
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str([_p for _p in _pl.Path(__file__).resolve().parents if (_p / 'repo_paths.py').exists()][0]))
from repo_paths import REPO, ANALYSIS, DATA, ORIG, SRC_ORIG, EXTERNAL  # repository-relative locations
import json, gzip
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PKG = Path(str(ANALYSIS)); OUT = PKG / "09_results/manuscript/figures"; OUT.mkdir(parents=True, exist_ok=True)
C_SIS, C_CISS, C_OIS, GRAY, INK, INK2 = "#2a78d6", "#eb6834", "#1baf7a", "#9a9a95", "#0b0b0b", "#52514e"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6,
                     "legend.frameon": False, "pdf.fonttype": 42})
TAU = 0.95
x = pd.read_csv(PKG / "04_cross_view/cross_view_P3.csv")
P4 = pd.read_csv(PKG / "02_populations/population_semantics_controls.tsv", sep="\t")
gc = PKG / "07_robustness_and_baselines/ged_controls_raw_aligned.csv"; gp = PKG / "07_robustness_and_baselines/ged_P3_recomputed.csv"
if gc.exists(): P4 = P4.merge(pd.read_csv(gc), on="control_id", how="left")
x["GED"] = x.merge(pd.read_csv(gp)[["mutant_id", "GED_recomputed"]], on="mutant_id", how="left").GED_recomputed.values if gp.exists() else x.GED_baseline
OPS = ["gate_deletion_1q", "gate_deletion_2q", "gate_insertion", "gate_reorder", "gate_substitution", "qubit_swap", "trojan_H", "trojan_NOT"]
OPN = ["Single-qubit\ndeletion", "Two-qubit\ndeletion", "Gate\ninsertion", "Gate\nreordering", "Gate\nsubstitution", "Qubit\nswap", "Trojan-H", "Trojan-NOT"]

# Figure 1: scores by operator and severity (3 x 8)
fig, axes = plt.subplots(3, 8, figsize=(7.2, 4.6), sharey=True)
for i, (lab, col, c) in enumerate((("SIS", "SIS", C_SIS), ("CISS", "IGS_main", C_CISS), ("OIS (ideal)", "B_ideal", C_OIS))):
    for j, op in enumerate(OPS):
        ax = axes[i, j]; g = x[x.operator == op]
        data = [g[g.severity == s][col].values for s in (0.1, 0.3, 0.6)]
        bp = ax.boxplot(data, widths=0.55, patch_artist=True, showfliers=True,
                        flierprops=dict(marker="o", markersize=1.8, markerfacecolor=c, markeredgecolor="none", alpha=0.5),
                        medianprops=dict(color=INK, linewidth=1.0), whiskerprops=dict(color=INK2, linewidth=0.6),
                        capprops=dict(color=INK2, linewidth=0.6), boxprops=dict(linewidth=0.6, edgecolor=INK2))
        for p in bp["boxes"]: p.set_facecolor(c); p.set_alpha(0.55)
        ax.axhline(TAU, color=INK2, lw=0.5, ls=(0, (3, 2)))
        ax.set_xticks([1, 2, 3]); ax.set_xticklabels(["0.1", "0.3", "0.6"], fontsize=6.5)
        ax.set_ylim(-0.03, 1.03)
        if i == 0: ax.set_title(OPN[j], fontsize=7, color=INK)
        if j == 0: ax.set_ylabel(lab)
        if i == 2 and j == 0: ax.set_xlabel("Severity", fontsize=7)
fig.tight_layout(pad=0.4, w_pad=0.3, h_pad=0.6)
fig.savefig(OUT / "fig_scores_by_operator_severity.pdf"); plt.close(fig)

# Figure 2: ROC, behavior-changing mutants (B_ideal<0.95) vs cancelling-pair controls
from sklearn.metrics import roc_curve, roc_auc_score
pos = x[x.B_ideal < TAU]
MET = [("GSS", "GSD_baseline", "raw_GSD", GRAY, ":"), ("EJS", "EJS_baseline", "raw_EJS", GRAY, "-."),
       ("GED", "GED", "raw_GED", "#4a3aa7", "-"), ("CISS edge only", "IGS_topology_only", "raw_IGS_topology_only", "#b8b8b3", "-"),
       ("GES", "GES_baseline", "raw_GES", INK, "-"), ("SIS", "SIS", "raw_SIS", C_SIS, "-"), ("CISS", "IGS_main", "raw_IGS_main", C_CISS, "-")]
fig, ax = plt.subplots(figsize=(3.4, 3.0))
for a in (0.05, 0.10, 0.20):
    ax.axvline(a, color="#d8d8d3", lw=0.6, zorder=0); ax.text(a + 0.008, 0.30, f"{int(a*100)}%", fontsize=6, color=INK2, rotation=90, va="bottom")
for name, mc, cc, col, ls in MET:
    if cc not in P4 or P4[cc].isna().any(): continue
    y = np.r_[np.ones(len(pos)), np.zeros(len(P4))]; s = -np.r_[pos[mc].values, P4[cc].values]
    f, t, _ = roc_curve(y, s); auc = roc_auc_score(y, s)
    ax.plot(f, t, color=col, ls=ls, lw=1.6 if name in ("SIS", "CISS", "GES", "GED") else 1.0, label=f"{name} ({auc:.2f})")
    fr = (P4[cc] < TAU).mean(); tr = (pos[mc] < TAU).mean()
    if name in ("SIS", "CISS", "GES", "GED"):
        ax.plot(fr, tr, "o", ms=5, color=col, mec="white", mew=1.0, zorder=5)
ax.plot([0, 1], [0, 1], color="#d8d8d3", lw=0.6)
ax.set_xlabel("Flag rate on cancelling-pair controls"); ax.set_ylabel("Sensitivity to behavioral change")
ax.set_xlim(0, 1); ax.set_ylim(0, 1.0); ax.legend(fontsize=6.3, loc="lower right", title="Metric (AUC)", title_fontsize=6.5)
fig.tight_layout(pad=0.3); fig.savefig(OUT / "fig_roc_matched.pdf"); plt.close(fig)

# Figure 3: observation process: (a) ideal vs sampled; (b) self-comparison null
sim = pd.read_csv(PKG / "03_exact_behavior/finite_shots/finite_shots_self_null_by_reference.csv")
fig, axs = plt.subplots(1, 2, figsize=(6.8, 2.7))
ax = axs[0]; p3 = x
ax.scatter(p3.B_ideal, p3.B_sampled, s=4, color=C_OIS, alpha=0.45, lw=0)
ax.plot([0, 1], [0, 1], color=INK2, lw=0.5); ax.axhline(TAU, color=INK2, lw=0.5, ls=(0, (3, 2))); ax.axvline(TAU, color=INK2, lw=0.5, ls=(0, (3, 2)))
ax.set_xlabel("OIS, ideal (exact distributions)"); ax.set_ylabel("OIS, sampled (1,024 shots, stored)"); ax.set_title("(a) Ideal vs. sampled OIS", fontsize=8, loc="left")
ax = axs[1]
ax.scatter(sim.ref_entropy_bits, sim["1024"], s=12, color=C_OIS, label="1,024 shots", lw=0, alpha=0.85)
ax.scatter(sim.ref_entropy_bits, sim["8192"], s=12, facecolor="white", edgecolor=INK2, lw=0.8, label="8,192 shots")
ax.set_xlabel("Output entropy of reference circuit (bits)"); ax.set_ylabel("P(OIS < 0.95) for an identical copy")
ax.set_title("(b) Self-comparison null, 86 references", fontsize=8, loc="left"); ax.legend(fontsize=6.5, loc="center right")
ax.set_ylim(-0.03, 1.03)
fig.tight_layout(pad=0.4); fig.savefig(OUT / "fig_observation_process.pdf"); plt.close(fig)

# Figure 4: Muskit per program
m = pd.read_csv(PKG / "08_muskit_external/data/muskit_exact_per_mutant.csv")
m["SPEC"] = ~m.spec_identical.astype(bool); m["PUB"] = m.OIS_published_mean < TAU; m["ORA"] = m.corrected_killed_at_least_once_spec.fillna(False).astype(bool)
progs = ["CE", "IQFT", "LittleBV", "QRAM"]
fig, axs = plt.subplots(1, 2, figsize=(6.8, 2.8))
ax = axs[0]; w = 0.26; xs = np.arange(4)
vals = [[100 * m[m.program == p].SPEC.mean() for p in progs], [100 * m[m.program == p].PUB.mean() for p in progs], [100 * m[m.program == p].ORA.mean() for p in progs]]
for k, (v, lab, col) in enumerate(zip(vals, ["Exact, specification", "Published OIS$_{ext}$", "Released oracle"], [C_OIS, GRAY, "#cfcfca"])):
    b = ax.bar(xs + (k - 1) * w, v, w - 0.03, color=col, label=lab)
ax.set_xticks(xs); ax.set_xticklabels(progs); ax.set_ylabel("Labelled behavior-changing (%)"); ax.set_ylim(0, 105)
ax.set_title("(a) Behavioral label by construct", fontsize=8, loc="left"); ax.legend(fontsize=6.3, loc="upper center", ncol=3, bbox_to_anchor=(0.5, -0.12), handlelength=1.2, columnspacing=0.8)
ax = axs[1]
cov = []
for p in progs:
    v = m[(m.program == p) & m.SPEC]; cov.append((100 * (v.SIS < TAU).mean(), 100 * (v.CISS < TAU).mean(), len(v)))
ax.bar(xs - 0.17, [c[0] for c in cov], 0.31, color=C_SIS, label="SIS")
ax.bar(xs + 0.17, [c[1] for c in cov], 0.31, color=C_CISS, label="CISS")
ax.set_xticks(xs); ax.set_xticklabels([f"{p}\n(n={c[2]})" for p, c in zip(progs, cov)]); ax.set_ylabel("Coverage (%)")
ax.set_ylim(0, 105); ax.legend(fontsize=6.5, loc="upper left"); ax.set_title("(b) Pre-execution coverage, exact construct", fontsize=8, loc="left")
fig.tight_layout(pad=0.4); fig.savefig(OUT / "fig_muskit_programs.pdf"); plt.close(fig)
print("figures written:", sorted(p.name for p in OUT.iterdir()))

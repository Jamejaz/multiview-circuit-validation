"""Write LaTeX table bodies from the manuscript CSVs (numbers are never typed by hand)."""
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str([_p for _p in _pl.Path(__file__).resolve().parents if (_p / 'repo_paths.py').exists()][0]))
from repo_paths import REPO, ANALYSIS, DATA, ORIG, SRC_ORIG, EXTERNAL  # repository-relative locations
import json
from pathlib import Path
import numpy as np, pandas as pd
PKG = Path(str(ANALYSIS)); T = PKG / "09_results/manuscript/tables"
f1 = lambda v: f"{v:.1f}" if pd.notna(v) else "n/a"
f3 = lambda v: f"{v:.3f}" if pd.notna(v) else "n/a"
def ints(v): return f"{int(v):,}"

# corpus
c = pd.read_csv(T / "corpus.csv")
rows = "\n".join(f"{r.Category} & {ints(r.refs)} & {ints(r.generated)} & {ints(r.effective)} & {ints(r.ois_refs)} & {ints(r.ois_effective)} \\\\" +
                 ("\n\\midrule" if r.Category == "Large" else "") for r in c.itertuples())
(T / "corpus.tex").write_text(rows)

# rq1 medians
m = pd.read_csv(T / "rq1_medians.csv")
rows = "\n".join(f"{r.Operator} & {r.n} & " + " & ".join(f3(getattr(r, f'_{k}')) for k in range(3, 12)) + " \\\\" for r in m.itertuples())
(T / "rq1_medians.tex").write_text(rows)

# blind spots
b = pd.read_csv(T / "blind_spots.csv")
out = []
for i, r in enumerate(b.itertuples()):
    lab = r.Group if r.Group != "All severities" else "\\textbf{All severities}"
    line = f"{lab} & {r.blind} & {f1(r.ciss_rec)}\\% & {f1(r.ois_rec)}\\% & {f1(r.ois_s_rec)}\\% & {r.both_missed} \\\\"
    if r.Group == "All severities":
        line = f"\\textbf{{All severities}} & \\textbf{{{r.blind}}} & \\textbf{{{f1(r.ciss_rec)}\\%}} & \\textbf{{{f1(r.ois_rec)}\\%}} & \\textbf{{{f1(r.ois_s_rec)}\\%}} & \\textbf{{{r.both_missed}}} \\\\"
        out.append("\\cmidrule(lr){1-6}"); out.append(line)
        out.append("\\midrule\n\\multicolumn{6}{@{}l}{\\textit{Panel B: Results by mutation operator}} \\\\\n\\addlinespace[2pt]")
    else:
        out.append(line)
(T / "blind_spots.tex").write_text("\\multicolumn{6}{@{}l}{\\textit{Panel A: Results by mutation severity}} \\\\\n\\addlinespace[2pt]\n" + "\n".join(out))

# metric comparison
mc = pd.read_csv(T / "metric_comparison.csv")
out = []
for r in mc.itertuples():
    name = r.Metric.replace("CISS ", "\\quad CISS, ") if r.Metric.startswith("CISS ") else r.Metric
    if r.Metric == "GSS": out.append("\\midrule")
    out.append(f"{name} & {f1(r.hidden)} & {f1(r.ctl_flag)} & {f1(r.nat_flag)} & {f3(r.auc) if pd.notna(r.auc) else 'n/a'} & "
               f"{f1(r.sens5)} & {f1(r.sens10)} & {r.rho_within:.2f} [{r.rho_lo:.2f}, {r.rho_hi:.2f}] \\\\")
(T / "metric_comparison.tex").write_text("\n".join(out))

# controls by type
ct = pd.read_csv(T / "controls_by_type.csv")
nm = {"XX_identity": "$X\\cdot X$", "HH_identity": "$H\\cdot H$", "S_Sdg_identity": "$S\\cdot S^{\\dagger}$", "CX_CX_identity": "$CX\\cdot CX$",
      "SWAP_SWAP_identity": "$\\mathrm{SWAP}\\cdot\\mathrm{SWAP}$"}
order = ["XX_identity", "HH_identity", "S_Sdg_identity", "CX_CX_identity", "SWAP_SWAP_identity"]
ct = ct.set_index("control_type").loc[order]
P4 = pd.read_csv(PKG / "02_populations/population_semantics_controls.tsv", sep="\t")
rows = [f"{nm[k]} & {int(r.n)} & {f1(r.SIS_core)} & {f1(r.CISS_core)} & {f1(r.SIS_raw)} & {f1(r.CISS_raw)} \\\\" for k, r in ct.iterrows()]
tot = lambda c: 100 * (P4[c] < 0.95).mean()
rows.append("\\midrule")
rows.append(f"All controls & {len(P4):,} & {f1(tot('orig_SIS_core'))} & {f1(tot('orig_CISS_core'))} & {f1(tot('raw_SIS'))} & {f1(tot('raw_IGS_main'))} \\\\")
x = pd.read_csv(PKG / "04_cross_view/cross_view_P3.csv"); nat = x[x.ideal_identical]
rows.append(f"Effective mutants with identical ideal output & {len(nat)} & \\multicolumn{{2}}{{c}}{{n/a}} & {f1(100*(nat.SIS<0.95).mean())} & {f1(100*(nat.IGS_main<0.95).mean())} \\\\")
(T / "controls_by_type.tex").write_text("\n".join(rows))

# matched operating points (SIS vs CISS)
F = pd.read_csv(PKG / "05_matched_operating_points/full_data_operating_points.csv")
B = pd.read_csv(PKG / "06_circuit_level_uncertainty/cluster_bootstrap_results.csv"); B = B[B.level == "reference_id"].set_index("quantity")
S = pd.read_csv(PKG / "05_matched_operating_points/matched_CISS_minus_SIS.csv").set_index("alpha")
rows = []
for a in (1, 5, 10, 20):
    fs = F[(F.metric == "SIS") & (F.operating_point == f"control_flag_{a}pct")].iloc[0]; fc = F[(F.metric == "CISS") & (F.operating_point == f"control_flag_{a}pct")].iloc[0]
    d = 100 * (fc.sensitivity - fs.sensitivity)
    if a in (5, 10):
        q = B.loc[f"matched{a}_diff"]; dd = f"{d:+.1f} [{100*q.ci_low:+.1f}, {100*q.ci_high:+.1f}]"
    else:
        dd = f"{d:+.1f}"
    share = S.loc[a / 100, "share_splits_CISS_gt_SIS"] * 100
    rows.append(f"{a}\\% & {fs.threshold:.3f} & {fc.threshold:.3f} & {f1(100*fs.sensitivity)} & {f1(100*fc.sensitivity)} & {dd} & {f1(share)} \\\\")
fs = F[(F.metric == "SIS") & (F.operating_point == "nominal_0.95")].iloc[0]; fc = F[(F.metric == "CISS") & (F.operating_point == "nominal_0.95")].iloc[0]
q = B.loc["coverage_diff_ideal"]
rows.append("\\midrule")
rows.append(f"Nominal $\\tau=0.95$ (SIS {f1(100*fs.control_flag_rate)}\\%, CISS {f1(100*fc.control_flag_rate)}\\%) & 0.950 & 0.950 & {f1(100*fs.sensitivity)} & {f1(100*fc.sensitivity)} & "
            f"{100*(fc.sensitivity-fs.sensitivity):+.1f} [{100*q.ci_low:+.1f}, {100*q.ci_high:+.1f}] & n/a \\\\")
(T / "matched.tex").write_text("\n".join(rows))

# threshold sensitivity
th = pd.read_csv(T / "threshold_sensitivity.csv")
(T / "threshold.tex").write_text("\n".join(f"{r.tau:.2f} & {r.blind} & {f1(r.ciss_rec)}\\% & {f1(r.ois_rec)}\\% & {f1(r.ctl_SIS)}\\% & {f1(r.ctl_CISS)}\\% \\\\" for r in th.itertuples()))

# Muskit per program
bp = pd.read_csv(PKG / "08_muskit_external/muskit_by_program.csv").set_index("program")
enc = pd.read_csv(PKG / "08_muskit_external/data/muskit_program_encodings.csv").set_index("program")
fam = pd.read_csv(PKG / "08_muskit_external/muskit_by_program_family.csv").set_index(["program", "family"])
pr = pd.read_csv(PKG / "08_muskit_external/muskit_ranking_top25.csv").set_index("program")
m = pd.read_csv(PKG / "08_muskit_external/data/muskit_exact_per_mutant.csv"); m["SPEC"] = ~m.spec_identical.astype(bool)
rows = []
for p in ["CE", "IQFT", "LittleBV", "QRAM"]:
    r = bp.loc[p]; v = m[(m.program == p) & m.SPEC]
    rep = fam.loc[(p, "Replace")]
    rows.append(f"{p} & {int(r.n)} & {enc.loc[p,'ORIGINAL_published_construct_JSD_mean']:.2f} & {f1(100*r.PUBOIS_rate)} & {f1(100*r.SPEC_rate)} & "
                f"{f1(100*r.PUBOIS_vs_SPEC_agreement)} & {int(r.ORACLE_kills_among_REF_identical)}/{int(r.REF_identical_n)} & "
                f"{f1(100*(v.SIS<0.95).mean())} & {f1(100*(v.CISS<0.95).mean())} & {int(rep.hidden_both_SPEC)}/{int(rep.n_SPEC)} & {f1(100*r.preserved_SPEC_CISS_flag)} \\\\")
(T / "muskit.tex").write_text("\n".join(rows))
print("tables written")

# capability map (definition-grounded)
cm = pd.read_csv(PKG / "04_cross_view/capability_map_definitional.csv")
OPN = {"gate_deletion_1q": "Single-qubit deletion", "gate_deletion_2q": "Two-qubit deletion", "gate_insertion": "Gate insertion",
       "gate_reorder": "Gate reordering", "gate_substitution": "Gate substitution", "qubit_swap": "Qubit swap", "trojan_H": "Trojan-H", "trojan_NOT": "Trojan-NOT"}
sym = {"INVARIANT": "I", "PARTIAL": "P", "CAPABLE": "C"}
pv = cm.pivot(index="operator", columns="metric", values="class")
ii = cm.drop_duplicates("operator").set_index("operator").ideal_identical_rate
rows = []
for op in OPN:
    rows.append(f"{OPN[op]} & " + " & ".join(sym[pv.loc[op, k]] for k in ["SIS", "CISS", "GSS", "EJS", "GES"]) + f" & {100*ii[op]:.1f} \\\\")
(T / "capability.tex").write_text("\n".join(rows))
print("capability written")

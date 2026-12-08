"""Recomputes every number used in the revised paper from the stored result files and prints it next to the
value used in the text. Run from this folder after the scripts of the subfolders."""
import json
from pathlib import Path
import pandas as pd
H = Path(__file__).resolve().parent
def chk(label, value, text):
    print(f"{'OK ' if str(text) == str(value) else 'XX '} {label}: computed {value} | text {text}")
c = pd.read_csv(H / "canonicalization/canonicalization_summary.csv"); e = json.load(open(H / "canonicalization/canonicalization_mutant_effects.json"))
chk("controls identical after canonicalization", e["merge"]["controls_identical_after"], 1140)
chk("mutants identical after (merge)", e["merge"]["identical_to_reference_after"], 16)
chk("of which behavior-changing", e["merge"]["identical_after_but_behavior_changing"], 0)
chk("max TVD canonical vs original", f'{max(e["merge"]["max_tv_canon_vs_uncanon"], e["cancel"]["max_tv_canon_vs_uncanon"]):.1e}', "2.2e-13")
k = pd.read_csv(H / "canonicalization_compiler/canon_compiler_summary.csv")
cs = k[k.comparison == "cross_stage"]; sa = k[k.comparison == "stage_aligned"]
chk("cross-stage controls removed", int(cs[cs.scores == "canonical"].controls_identical_after.iloc[0]), 313)
r = cs[cs.scores == "raw"].AUC; q = cs[cs.scores == "canonical"].AUC
chk("cross raw AUC range", f"{r.min():.3f}-{r.max():.3f}", "0.560-0.642"); chk("cross canonical AUC range", f"{q.min():.3f}-{q.max():.3f}", "0.562-0.775")
chk("stage-aligned removed", int(sa[sa.scores == "canonical"].controls_identical_after.iloc[0]), 0)
x = sa[sa.scores == "canonical"].set_index("metric").AUC
chk("stage canonical SIS/GSS/GED", f"{x.SIS:.3f}/{x.GSS:.3f}/{x.GED:.3f}", "0.785/0.781/0.312")
f = json.load(open(H / "first_order/first_order_facts.json")); s = pd.read_csv(H / "first_order/first_order_summary.csv").set_index("metric")
chk("first-order generated/effective/beh/unchanged", f'{f["generated"]}/{f["effective"]}/{f["behavior_changing"]}/{f["unchanged_output_effective"]}', "3233/3214/2488/701")
chk("first-order coverage SIS/CISS/GES/GED", "/".join(f"{100*s.coverage_0_95[m]:.1f}" for m in ["SIS", "CISS", "GES", "GED"]), "11.1/75.6/22.2/27.6")
chk("first-order AUC range", f"{s.AUC_vs_controls.min():.3f}-{s.AUC_vs_controls.max():.3f}", "0.237-0.446")
chk("first-order GED 10%", f"{100*s.sens_10_all_controls.GED:.1f}", "11.3")
chk("first-order max other 10%", f"{100*s.drop('GED').sens_10_all_controls.max():.1f}", "3.6")
qf = json.load(open(H / "qcec/qcec_facts.json"))
chk("QCEC labels", qf["labels"], {"not_equivalent": 2455, "undecided": 362, "unsupported": 279, "equivalent": 48})
chk("QCEC large undecided / not_eq / eq", f'{qf["labels_by_size"][">14q"]["undecided"]}/{qf["labels_by_size"][">14q"]["not_equivalent"]}/{qf["labels_by_size"][">14q"]["equivalent"]}', "361/701/6")
chk("QCEC equivalent but all-zero changed", qf["equivalent_but_allzero_changed"], 0)
chk("QCEC not-eq but all-zero identical", qf["not_equivalent_but_allzero_identical"], 94)
oi = json.load(open(H / "qcec/other_inputs.json")); chk("differs on another input / none", f'{oi["differs_on_another_input"]}/{oi["no_difference_all_inputs_checked"]}', "52/42")
v = json.load(open(H / "qcec/validation.json"))["counts"]; chk("validation false non-equivalence", sum(n for k_, n in v.items() if "false_not_eq" in k_), 57)
chk("validation unsound", sum(n for k_, n in v.items() if "unsound" in k_), 0)
fl = qf["flag_rate_at_0_95_by_label"]["not_equivalent|all"]; chk("QCEC not-eq coverage SIS/CISS/GES/GED", "/".join(f"{100*fl[m]:.1f}" for m in ["SIS", "CISS", "GES", "GED"]), "72.1/93.1/93.7/83.4")
fl = qf["flag_rate_at_0_95_by_label"]["not_equivalent|>14q"]; chk("QCEC not-eq >14q", "/".join(f"{100*fl[m]:.1f}" for m in ["SIS", "CISS", "GES", "GED"]), "68.8/89.3/89.2/70.2")
fl = qf["flag_rate_at_0_95_by_label"]["equivalent|all"]; vals = [100 * fl[m] for m in ["SIS", "CISS", "GSS", "GES", "GED"]]
chk("QCEC equivalent flag range (no EJS)", f"{min(vals):.1f}-{max(vals):.1f}", "66.7-87.5"); chk("EJS on equivalent", f"{round(fl['EJS']*48)} of 48", "3 of 48")
au = qf["AUC_nonequivalent_vs_equivalent"]; chk("AUC range", f"{min(au.values()):.3f}-{max(au.values()):.3f}", "0.449-0.696")
sn = json.load(open(H / "shot_noise_effective/shot_noise_effective_only.json"))["effective_only"]
chk("shot noise", f'{sn["n"]}/{100*sn["share_with_flip_among_1024_replicates"]:.1f}/{sn["mean_replicate_sd"]:.3f}/{100*sn["share_8192_agrees_with_stored"]:.1f}/{sn["exact_output_identical_to_reference"]}', "78/23.1/0.010/55.1/72")

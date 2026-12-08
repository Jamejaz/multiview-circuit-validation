"""
Step 01-02 (regeneration and populations): freeze the analytical populations P1-P5 and run the invariant checks.

Population rules (fixed before looking at downstream outcomes):
  P1 GENERATED            all 3,192 (reference, operator, severity) rows of full_metric_corpus.csv.
  P2 EFFECTIVE            P1 rows whose regenerated mutant differs from its reference.
                          status NON_APPLICABLE_OR_UNCHANGED  : mutant instruction list identical to reference
                          status UNCHANGED_UP_TO_COMMUTATION  : instruction list differs only by reordering
                                                                that qiskit's DAG equality treats as the same circuit
                          Both are excluded from P2 and kept, labelled, in P1.
  P3 EXACT_BEHAVIOR       P2 rows among the 86 OIS-compatible (<=14-qubit) references.
                          P3_legacy (all 2,064 OIS rows incl. unchanged) is also listed for continuity.
  P4 SEMANTICS_CONTROLS   all 1,140 stored controls (original records), with replay verification and
                          the raw-aligned companion scores; control definition unchanged.
  P5 MUSKIT               all 1,496 evaluated Muskit mutants, program and operator family.
Every manifest is written as TSV with a SHA-256 fingerprint recorded in the freeze report.
"""
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str([_p for _p in _pl.Path(__file__).resolve().parents if (_p / 'repo_paths.py').exists()][0]))
from repo_paths import REPO, ANALYSIS, DATA, ORIG, SRC_ORIG, EXTERNAL  # repository-relative locations
import hashlib, json, sys, platform, datetime
from pathlib import Path
import pandas as pd, numpy as np

PKG = Path(str(ANALYSIS))
MAN = PKG / "02_populations"; MAN.mkdir(exist_ok=True)
CORPUS = Path(str(ORIG / 'full_metric_corpus.csv'))
SIG = PKG / "01_mutant_regeneration/regenerated/mutant_signatures.csv"
VER = PKG / "01_mutant_regeneration/regenerated/regeneration_verification.csv"
CTRL = Path(str(ORIG / "semantics_preserving_exact_controls.csv"))
CREP = PKG / "01_mutant_regeneration/controls_replay/controls_replay.csv"
MUS = Path(str(ORIG / "muskit_analysis_ready_corrected.csv"))
SEL = Path(str(ORIG / "seed_selected_circuits.csv"))

def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def algo(name):
    return name.replace("_transpiled", "")[:-5]

checks = []
def check(label, ok, detail=""):
    checks.append((label, bool(ok), detail)); print(("PASS " if ok else "FAIL ") + label, detail)

corp = pd.read_csv(CORPUS); sig = pd.read_csv(SIG); ver = pd.read_csv(VER)
sel = pd.read_csv(SEL); sel["fname"] = sel.name.str.split("/").str[-1]
rel = dict(zip(sel.fname, sel.name))

# P1
p1 = corp.merge(sig, on=["name", "anomaly", "severity"], how="left", validate="1:1") \
         .merge(ver[["name", "anomaly", "severity", "n_mismatch", "n_exact", "stream"]], on=["name", "anomaly", "severity"], how="left", validate="1:1")
p1["mutant_id"] = p1.name.str[:-5] + "__" + p1.anomaly + "__" + p1.severity.astype(str)
p1["reference_id"] = p1.name; p1["reference_path"] = p1.name.map(rel); p1["algorithm_id"] = p1.name.map(algo)
p1["regeneration_verified"] = p1.n_mismatch == 0
p1["mutation_status"] = np.where(p1.identical_instruction_list, "NON_APPLICABLE_OR_UNCHANGED",
                          np.where(p1.qiskit_circuit_equal, "UNCHANGED_UP_TO_COMMUTATION", "EFFECTIVE"))
p1["ois_compatible"] = p1.OIS.notna()
p1cols = ["mutant_id", "reference_id", "algorithm_id", "reference_path", "anomaly", "severity", "size_category", "corpus_tag",
          "qubits", "gates", "mutation_status", "ois_compatible", "regeneration_verified", "stream", "mutant_file",
          "mutant_sha256", "reference_sha256", "mutant_n_instructions", "reference_n_instructions"]
P1 = p1[p1cols].rename(columns={"anomaly": "operator"})
P1.to_csv(MAN / "population_generated.tsv", sep="\t", index=False)

check("P1 has 3,192 rows", len(P1) == 3192, str(len(P1)))
check("P1 no duplicate mutant IDs", P1.mutant_id.is_unique)
check("P1 every mutant maps to exactly one reference (133 references, 24 rows each)",
      P1.reference_id.nunique() == 133 and (P1.groupby("reference_id").size() == 24).all() and P1.reference_path.notna().all())
check("P1 operator values valid (8 operators)", set(P1.operator) == {"gate_deletion_1q", "gate_deletion_2q", "gate_insertion", "gate_reorder",
      "gate_substitution", "qubit_swap", "trojan_H", "trojan_NOT"})
check("P1 severity values valid {0.1,0.3,0.6}", set(P1.severity) == {0.1, 0.3, 0.6})
check("P1 every row regenerated and fingerprint-verified (9 stored scalars)", P1.regeneration_verified.all(),
      f"{int(P1.regeneration_verified.sum())}/3192")

# unchanged cases truly match the reference: re-check from the regenerated QASM text
from qiskit import QuantumCircuit, qasm2
QB = Path(str(DATA / 'QASMBench')); MQ = PKG / "01_mutant_regeneration/regenerated/qasm"
bad = 0; sis_ok = 0
unch = P1[P1.mutation_status != "EFFECTIVE"]
for r in unch.itertuples():
    ref = QuantumCircuit.from_qasm_file(str(QB / r.reference_path)); mut = QuantumCircuit.from_qasm_file(str(MQ / r.mutant_file))
    if r.mutation_status == "NON_APPLICABLE_OR_UNCHANGED":
        bad += qasm2.dumps(ref) != qasm2.dumps(mut)
    else:
        bad += not (ref == mut)
check("Unchanged cases truly match the reference (re-loaded from QASM)", bad == 0, f"{len(unch)} cases, {bad} mismatches")
unch_stored = corp.merge(P1[["mutant_id", "reference_id", "operator", "severity", "mutation_status"]].rename(columns={"reference_id": "name", "operator": "anomaly"}),
                         on=["name", "anomaly", "severity"])
u = unch_stored[unch_stored.mutation_status == "NON_APPLICABLE_OR_UNCHANGED"]
check("Identical-instruction-list cases have stored SIS = 1 and CISS = 1", ((u.SIS == 1) & (u.IGS_main == 1)).all(),
      f"SIS=1: {(u.SIS==1).sum()}/{len(u)}; CISS=1: {(u.IGS_main==1).sum()}/{len(u)}")
uc = unch_stored[unch_stored.mutation_status == "UNCHANGED_UP_TO_COMMUTATION"]
print("INFO commutation-equal cases (stored SIS, CISS):", uc[["mutant_id", "SIS", "IGS_main"]].values.tolist())

# P2
P2 = P1[P1.mutation_status == "EFFECTIVE"].copy()
P2.to_csv(MAN / "population_effective.tsv", sep="\t", index=False)
check("P2 subset of P1", P2.mutant_id.isin(P1.mutant_id).all(), f"{len(P2)} rows")

# P3
P3 = P2[P2.ois_compatible].copy()
P3.to_csv(MAN / "population_exact_behavior.tsv", sep="\t", index=False)
P3L = P1[P1.ois_compatible]
check("P3 is a defined subset of P2", P3.mutant_id.isin(P2.mutant_id).all(), f"{len(P3)} rows, {P3.reference_id.nunique()} refs")
check("P3_legacy = 86 refs / 2,064 rows, all <=14 qubits", len(P3L) == 2064 and P3L.reference_id.nunique() == 86 and P3L.qubits.max() <= 14)

# P4
ctrl = pd.read_csv(CTRL)
ctrl["control_id"] = ctrl.name.str[:-5] + "__" + ctrl.control_type + "__" + ctrl.repeat.astype(str)
ctrl["algorithm_id"] = ctrl.name.map(algo)
rep = pd.read_csv(CREP)
rep["control_id"] = rep.name.str[:-5] + "__" + rep.control_type + "__" + rep.repeat.astype(str)
P4 = ctrl.merge(rep.drop(columns=["name", "control_type", "repeat"]), on="control_id", how="left", validate="1:1")
P4 = P4.rename(columns={"name": "reference_id"})
P4.to_csv(MAN / "population_semantics_controls.tsv", sep="\t", index=False)
check("P4 has 1,140 controls", len(P4) == 1140, str(len(P4)))
check("P4 no duplicate control IDs", P4.control_id.is_unique)
check("P4 every stored control replayed and verified exactly (SIS, CISS, 5 components)", P4.verified.fillna(False).all(),
      f"{int(P4.verified.fillna(False).sum())}/1140")
# stored flag: recorded as a finding (BUG-C1), not used as a population criterion
nf = P4[~P4.exact_behavior_preserved]
check("P4 stored non-preserved flags are all floating-point artefacts (fidelity 1, TVD 0, JSD NaN or <1e-7)",
      ((nf.Exact_Fidelity == 1.0) & (nf.Exact_TVD == 0.0) & (nf.Exact_JSD.isna() | (nf.Exact_JSD < 1e-7))).all(),
      f"{len(nf)} stored as not preserved; types {nf.control_type.value_counts().to_dict()}")
check("P4 exact behaviour preserved on raw-aligned controls (TVD_joint <= 1e-9)", (P4.raw_TVD_joint <= 1e-9).all(),
      f"max TVD {P4.raw_TVD_joint.max():.2e}")
check("No control leaks into destructive populations", not set(P4.control_id) & set(P1.mutant_id)
      and not P1.operator.str.contains("identity").any())
check("P4 references are a subset of P3 references", set(P4.reference_id) <= set(P3L.reference_id),
      f"{P4.reference_id.nunique()} refs")

# P5
mus = pd.read_csv(MUS)
mus["mutant_id_muskit"] = mus.program + "__" + mus.mutant_key
P5 = mus[["mutant_id_muskit", "program", "mutant_name", "mutant_key", "mutation_operator", "filename_mutated_gate",
          "inferred_added_gate", "inferred_removed_gate", "inferred_replacement", "reference_qubits", "SIS", "CISS",
          "JSD_published_mean", "OIS_published_mean", "corrected_oracle_impact_rate_spec_determinate",
          "corrected_killed_at_least_once_spec", "visibility_class_primary"]].copy()
P5.to_csv(MAN / "population_muskit.tsv", sep="\t", index=False)
check("P5 has 1,496 Muskit mutants", len(P5) == 1496, str(len(P5)))
check("P5 no duplicate Muskit IDs", P5.mutant_id_muskit.is_unique)
check("P5 four programs", set(P5.program) == {"CE", "IQFT", "LittleBV", "QRAM"}, P5.program.value_counts().to_dict().__str__())
check("P5 operator families valid", set(P5.mutation_operator) <= {"Add", "Remove", "Replace"}, P5.mutation_operator.value_counts().to_dict().__str__())
check("Muskit logically separate (no ID overlap with P1/P4)", not (set(P5.mutant_id_muskit) & (set(P1.mutant_id) | set(P4.control_id))))

# report
files = ["population_generated.tsv", "population_effective.tsv", "population_exact_behavior.tsv",
         "population_semantics_controls.tsv", "population_muskit.tsv"]
hashes = {f: sha(MAN / f) for f in files}
stat = P1.mutation_status.value_counts().to_dict()
by_op = pd.crosstab(P1.operator, P1.mutation_status)
by_op_p3 = pd.crosstab(P1[P1.ois_compatible].operator, P1[P1.ois_compatible].mutation_status)
facts = {"P1": len(P1), "P2": len(P2), "P3": len(P3), "P3_refs": int(P3.reference_id.nunique()), "P3_legacy": len(P3L),
         "P4": len(P4), "P4_refs": int(P4.reference_id.nunique()), "P5": len(P5), "status_counts": stat,
         "algorithms_P3": int(P3.algorithm_id.nunique()), "algorithms_P1": int(P1.algorithm_id.nunique()),
         "checks_passed": sum(c[1] for c in checks), "checks_total": len(checks), "hashes": hashes,
         "timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "python": sys.version.split()[0]}
json.dump(facts, open(MAN / "population_facts.json", "w"), indent=2, default=str)
with open(MAN / "population_status_by_operator.md", "w") as f:
    f.write("P1 (all 133 refs)\n\n" + by_op.to_markdown() + "\n\nP3 scope (86 refs)\n\n" + by_op_p3.to_markdown() + "\n")
print(json.dumps(facts, indent=2, default=str))
print(by_op); print(by_op_p3)

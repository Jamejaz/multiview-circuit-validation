"""Freeze the reference and mutant manifests BEFORE any compilation (metadata only, no scores).

Eligible references: the 76 references with semantics-preserving controls (the unitary-compatible set used
for the study's P4 controls); every one of them is in P3 (exact behaviour available).
Eligible mutants: their P3 mutants (effective, fingerprint-verified, regenerated with seed 42).

Pilot rule (fixed in advance):
  * one row per algorithm_id (39); key = (qubits, gate count, algorithm_id) of its non-transpiled variant
    when eligible, otherwise of its transpiled variant;
  * sort by the key and take positions round(i*(39-1)/9), i = 0..9 (systematic sample across width and size);
  * use the non-transpiled variant when eligible;
  * two mutants per pilot reference: the two smallest SHA-256(mutant_id).
Full study: all 76 references and all their P3 mutants.
Writes manifests in the protocol's format plus metadata columns, and their SHA-256 in manifest_hashes.json.
"""
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str([_p for _p in _pl.Path(__file__).resolve().parents if (_p / 'repo_paths.py').exists()][0]))
from repo_paths import ANALYSIS, DATA
import hashlib, json
from pathlib import Path
import pandas as pd

A = Path(ANALYSIS); OUT = A / "10_compiler_controls" / "manifests"; OUT.mkdir(parents=True, exist_ok=True)
P4 = pd.read_csv(A / "02_populations/population_semantics_controls.tsv", sep="\t")
P3 = pd.read_csv(A / "02_populations/population_exact_behavior.tsv", sep="\t")
P1 = pd.read_csv(A / "02_populations/population_generated.tsv", sep="\t")
refs = P4.groupby("reference_id").agg(algorithm_id=("algorithm_id", "first"), family=("family", "first"),
                                      qubits=("qubits", "first"), gates=("original_gates", "first")).reset_index()
path = P1.drop_duplicates("reference_id").set_index("reference_id").reference_path
refs["qasm_path"] = refs.reference_id.map(lambda r: str(Path("../../../data/QASMBench") / path[r]))
refs["circuit_id"] = refs.reference_id.str.replace(".qasm", "", regex=False)
refs["transpiled_variant"] = refs.reference_id.str.contains("_transpiled")
refs = refs.sort_values("circuit_id")
cols = ["circuit_id", "algorithm_id", "family", "qasm_path", "qubits", "gates", "transpiled_variant"]

mut = P3[P3.reference_id.isin(refs.reference_id)].copy()
mut["circuit_id"] = mut.reference_id.str.replace(".qasm", "", regex=False)
mut["qasm_path"] = mut.mutant_file.map(lambda f: str(Path("../../01_mutant_regeneration/regenerated/qasm") / f))
mut = mut.rename(columns={"operator": "mutation_operator"}).sort_values("mutant_id")
mcols = ["circuit_id", "mutant_id", "mutation_operator", "severity", "qasm_path", "mutant_sha256"]

def pick(g):
    nt = g[~g.transpiled_variant]
    return (nt if len(nt) else g).iloc[0]
alg = refs.groupby("algorithm_id", group_keys=False).apply(pick).reset_index(drop=True)
alg = alg.sort_values(["qubits", "gates", "algorithm_id"]).reset_index(drop=True)
K = len(alg); pos = sorted({round(i * (K - 1) / 9) for i in range(10)})
pilot = alg.loc[pos].sort_values("circuit_id")
mut["h"] = mut.mutant_id.map(lambda s: hashlib.sha256(s.encode()).hexdigest())
pm = mut[mut.circuit_id.isin(pilot.circuit_id)].sort_values("h").groupby("circuit_id").head(2).sort_values("mutant_id")

files = {"references_full.csv": refs[cols], "mutants_full.csv": mut[mcols],
         "references_pilot.csv": pilot[cols], "mutants_pilot.csv": pm[mcols]}
hashes = {}
for fn, df in files.items():
    df.to_csv(OUT / fn, index=False)
    hashes[fn] = hashlib.sha256((OUT / fn).read_bytes()).hexdigest()
# hashes of every referenced QASM file
qh = {}
for df in (refs, mut):
    for p in df.qasm_path:
        f = (OUT / p).resolve(); qh[p] = hashlib.sha256(f.read_bytes()).hexdigest()
json.dump({"manifests": hashes, "qasm_files": qh, "pilot_positions": pos, "n_algorithms": K,
           "n_references_full": len(refs), "n_mutants_full": len(mut),
           "n_references_pilot": len(pilot), "n_mutants_pilot": len(pm)}, open(OUT / "manifest_hashes.json", "w"), indent=1)
print(pilot[cols].to_string(index=False)); print(len(refs), len(mut), len(pilot), len(pm))

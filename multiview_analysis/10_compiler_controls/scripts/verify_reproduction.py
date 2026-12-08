"""Gate 0 (HOLD if it fails): the bridge must reproduce frozen study values before any compiler run.

Sample (fixed before scoring): among P3 pairs whose reference is one of the 76 references with
semantics-preserving controls (the unitary-compatible set), the 30 mutant_ids with the smallest
SHA-256(mutant_id). No score is used for selection.
Compared values and tolerances:
  SIS, CISS(IGS_main), GSS(GSD_baseline), EJS, GES : full_metric_corpus.csv, 6 decimals -> |diff| <= 5e-7
  GED : the study's GED values (07_robustness_and_baselines/ged_P3_recomputed.csv) -> |diff| <= 5e-7
  exact OIS (B_ideal) : 03_exact_behavior/exact_distributions/exact_pairs.csv -> |diff| <= 1e-8
"""
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str(_pl.Path(__file__).resolve().parent))
import paper_bridge as B
import hashlib, json, time
from pathlib import Path
import pandas as pd
from qiskit import QuantumCircuit

B.warm_unitary_cache()
A = Path(B.ANALYSIS); OUT = A / "10_compiler_controls" / "gate0_reproduction"; OUT.mkdir(parents=True, exist_ok=True)
P1 = pd.read_csv(A / "02_populations/population_generated.tsv", sep="\t")
P3 = pd.read_csv(A / "02_populations/population_exact_behavior.tsv", sep="\t")
P4 = pd.read_csv(A / "02_populations/population_semantics_controls.tsv", sep="\t")
corp = pd.read_csv(Path(B.SRC_ORIG).parent / "study_results/full_metric_corpus.csv")
gedv = pd.read_csv(A / "07_robustness_and_baselines/ged_P3_recomputed.csv").set_index("mutant_id")
ex = pd.read_csv(A / "03_exact_behavior/exact_distributions/exact_pairs.csv").set_index("mutant_id")
elig = set(P4.reference_id)
c = P3[P3.reference_id.isin(elig)].copy()
c["h"] = c.mutant_id.map(lambda s: hashlib.sha256(s.encode()).hexdigest())
sample = c.sort_values("h").head(30)
cs = corp.set_index(["name", "anomaly", "severity"])
rows = []
for r in sample.itertuples():
    ref = QuantumCircuit.from_qasm_file(str(B.QB / r.reference_path))
    mut = QuantumCircuit.from_qasm_file(str(A / "01_mutant_regeneration/regenerated/qasm" / r.mutant_file))
    t0 = time.perf_counter(); s = B.score_pair(ref, mut); ts = time.perf_counter() - t0
    pj, _, _ = B.exact_joint(ref); mj, _, _ = B.exact_joint(mut)
    st = cs.loc[(r.reference_id, r.operator, r.severity)]
    stored = {"SIS": st.SIS, "CISS": st.IGS_main, "GSS": st.GSD_baseline, "EJS": st.EJS_baseline,
              "GES": st.GES_baseline, "GED": gedv.loc[r.mutant_id, "GED_recomputed"]}
    row = {"mutant_id": r.mutant_id, "score_time_s": ts}
    for k in B.METRICS:
        row[f"{k}_bridge"] = s[k]; row[f"{k}_stored"] = stored[k]; row[f"{k}_ok"] = abs(s[k] - stored[k]) <= 5e-7
    bi = B.b_ideal(pj, mj)
    row.update(B_ideal_bridge=bi, B_ideal_stored=ex.loc[r.mutant_id, "B_ideal"],
               B_ideal_ok=abs(bi - ex.loc[r.mutant_id, "B_ideal"]) <= 1e-8)
    rows.append(row)
R = pd.DataFrame(rows); R.to_csv(OUT / "reproduction_check.csv", index=False)
ok_cols = [f"{k}_ok" for k in B.METRICS] + ["B_ideal_ok"]
summ = {"pairs": len(R), **{k: int(R[k].sum()) for k in ok_cols},
        "all_pass": bool(R[ok_cols].all().all()),
        "tolerances": {"scores": 5e-7, "B_ideal": 1e-8},
        "cache": "unitary-fingerprint cache warmed in corpus row order (see paper_bridge.warm_unitary_cache)",
        "selection": "30 smallest sha256(mutant_id) among P3 pairs of the 76 unitary-compatible references"}
summ["gate0"] = "PASS" if summ["all_pass"] else "HOLD"
json.dump(summ, open(OUT / "reproduction_summary.json", "w"), indent=2)
print(json.dumps(summ, indent=2))

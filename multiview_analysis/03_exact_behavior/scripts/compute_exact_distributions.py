"""
Step 03 (exact behavior) bulk computation: exact ideal output distributions for every P3 reference-mutant pair.

Inputs
  * 86 OIS-compatible references: original QASMBench files (read-only upload).
  * mutants: fingerprint-verified regenerated OpenQASM 2 files
    (01_mutant_regeneration/regenerated/qasm), produced by regenerate_primary_mutants.py.
  * stored B_sampled: OIS column of full_metric_corpus.csv (1024 shots, unseeded Aer, reference
    counts cached per (circuit, operator) and shared across severities).
Round-trip guard: every reloaded mutant is re-scored with the manuscript-era SIS and CISS code
  (v2 source) and must reproduce the stored SIS and IGS_main; failures are recorded, not dropped.
Execution configuration reproduced exactly: circuit.copy().measure_all(inplace=False), ideal
  noiseless execution, joint key over all classical registers (what OIS compared).
Outputs (03_exact_behavior/exact_distributions/)
  exact_pairs.csv       one row per P3 pair (plus P1-level OIS rows that are unchanged; flagged)
  exact_references.csv  one row per reference
  dists/<ref>.json.gz   exact joint distributions of the reference and all its mutants (for Step 03 (finite shots))
"""
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str([_p for _p in _pl.Path(__file__).resolve().parents if (_p / 'repo_paths.py').exists()][0]))
from repo_paths import REPO, ANALYSIS, DATA, ORIG, SRC_ORIG, EXTERNAL  # repository-relative locations
import gzip, hashlib, json, sys, time, types
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd

PKG = Path(str(ANALYSIS))
sys.path.insert(0, str(PKG / "03_exact_behavior"))
from exact_engine import exact_distribution, jsd_base2, tvd, entropy_bits

QB = Path(str(DATA / 'QASMBench'))
SEL = Path(str(ORIG / "seed_selected_circuits.csv"))
CORPUS = Path(str(ORIG / 'full_metric_corpus.csv'))
SRC = Path(str(SRC_ORIG / "mutation_pipeline.py"))
MQ = PKG / "01_mutant_regeneration" / "regenerated" / "qasm"
SIG = PKG / "01_mutant_regeneration" / "regenerated" / "mutant_signatures.csv"
OUT = PKG / "03_exact_behavior" / "exact_distributions"; (OUT / "dists").mkdir(parents=True, exist_ok=True)

def dist_sha(d):
    s = json.dumps(sorted((k, round(v, 15)) for k, v in d.items()))
    return hashlib.sha256(s.encode()).hexdigest()[:16]

_P = None
def v2():
    global _P
    if _P is None:
        src = SRC.read_text()
        a = 'ROOT_FOLDER = r"data/QASMBench"'
        b = 'OUTPUT_DIR = r"results"'
        src = src.replace(a, f'ROOT_FOLDER = r"{QB}"').replace(b, f'OUTPUT_DIR = r"{OUT / "_v2_unused"}"')
        _P = types.ModuleType("v2"); exec(compile(src, str(SRC), "exec"), _P.__dict__)
    return _P

def work(args):
    name, rel, rows = args
    from qiskit import QuantumCircuit
    P = v2()
    t0 = time.time()
    ref = QuantumCircuit.from_qasm_file(str(QB / rel))
    rj, rm, rinfo = exact_distribution(ref)
    # joint key space of 2^(qubits+clbits); above 2^24 the mutant joint distribution is accumulated only on the
    # reference support plus one pooled OTHER key (exact for JSD and TVD; see exact_engine.exact_distribution)
    restrict = set(rj) if ref.num_qubits + ref.num_clbits > 24 else None
    g_main = P.build_labeled_interaction_graph(ref, use_unitary=True)
    out, dists = [], {"reference": rj}
    for r in rows:
        mut = QuantumCircuit.from_qasm_file(str(MQ / r["mutant_file"]))
        sis = P.compute_sis(ref, mut)
        ciss = P.compute_igsl_generic(ref, mut, P.MAIN_WEIGHTS, True, g_main)
        mj, mm, minfo = exact_distribution(mut, restrict_to=restrict)
        jsd = jsd_base2(rj, mj); jsd_m = jsd_base2(rm, mm)
        dists[r["mutant_id"]] = mj
        out.append({**r,
                    "roundtrip_SIS_ok": bool(np.isclose(sis, r["SIS"], atol=5e-7, rtol=0)),
                    "roundtrip_CISS_ok": bool(np.isclose(ciss, r["IGS_main"], atol=5e-7, rtol=0)),
                    "ref_dist_id": dist_sha(rj), "mut_dist_id": dist_sha(mj),
                    "ref_support": len(rj), "mut_support": len(mj),
                    "ref_entropy_bits": entropy_bits(rj), "mut_entropy_bits": (entropy_bits(mj) if restrict is None else float("nan")),
                    "joint_restricted_to_ref_support": restrict is not None, "mut_mass_outside_ref_support": mj.get("__OTHER__", 0.0),
                    "ref_max_prob": max(rj.values()), "mut_max_prob": max(mj.values()),
                    "JSD_exact": jsd, "B_ideal": 1 - jsd, "TVD_exact": tvd(rj, mj),
                    "JSD_exact_meas": jsd_m, "B_ideal_meas": 1 - jsd_m, "TVD_exact_meas": tvd(rm, mm),
                    "B_sampled": r["OIS"], "abs_diff": abs((1 - jsd) - r["OIS"]),
                    "mut_branch_measures": minfo["branch_measures"], "mut_resets": minfo["resets"],
                    "mut_conditionals": minfo["conditionals"], "mut_norm_err": abs(minfo["norm_before_renorm"] - 1),
                    "engine_mode": minfo["mode"]})
    with gzip.open(OUT / "dists" / f"{name[:-5]}.json.gz", "wt") as f:
        json.dump(dists, f)
    refrow = {"reference_id": name, "rel_path": rel, "qubits": ref.num_qubits, "clbits_orig": ref.num_clbits,
              "ref_dist_id": dist_sha(rj), "support": len(rj), "support_meas": len(rm),
              "entropy_bits": entropy_bits(rj), "entropy_bits_meas": entropy_bits(rm), "max_prob": max(rj.values()),
              "branch_measures": rinfo["branch_measures"], "resets": rinfo["resets"],
              "conditionals": rinfo["conditionals"], "norm_err": abs(rinfo["norm_before_renorm"] - 1),
              "sec": round(time.time() - t0, 2)}
    return out, refrow

if __name__ == "__main__":
    corp = pd.read_csv(CORPUS)
    sig = pd.read_csv(SIG)
    sel = pd.read_csv(SEL); sel["fname"] = sel["name"].str.split("/").str[-1]
    rel = dict(zip(sel.fname, sel.name))
    d = corp[corp.OIS.notna()].merge(sig[["name", "anomaly", "severity", "mutant_file", "identical_instruction_list", "qiskit_circuit_equal"]],
                                    on=["name", "anomaly", "severity"], how="left", validate="1:1")
    assert d.mutant_file.notna().all() and len(d) == 2064
    d["mutant_id"] = d.name.str[:-5] + "__" + d.anomaly + "__" + d.severity.astype(str)
    cols = ["mutant_id", "name", "anomaly", "severity", "qubits", "gates", "size_category", "corpus_tag", "SIS", "IGS_main", "OIS",
            "mutant_file", "identical_instruction_list", "qiskit_circuit_equal"]
    jobs = [(n, rel[n], g[cols].to_dict("records")) for n, g in d.groupby("name", sort=False)]
    jobs.sort(key=lambda j: -j[2][0]["qubits"])          # largest first for load balance
    t0 = time.time(); allrows, refs = [], []
    # sequential: forked pool workers were OOM-killed on their first task (see logs/*_OOM_*.log); the same
    # task completes in 1.7 s / <200 MB in-process, so the pool is not used.
    for k, (rows, rr) in enumerate(map(work, jobs), 1):
        allrows += rows; refs.append(rr)
        print(f"[{k:2d}/86] {rr['reference_id']:45s} q={rr['qubits']:2d} {rr['sec']:7.1f}s total {time.time()-t0:7.1f}s", flush=True)
    pairs = pd.DataFrame(allrows).rename(columns={"name": "reference_id", "anomaly": "operator"})
    pairs = pairs.sort_values(["reference_id", "operator", "severity"]).reset_index(drop=True)
    pairs.to_csv(OUT / "exact_pairs.csv", index=False)
    pd.DataFrame(refs).sort_values("reference_id").to_csv(OUT / "exact_references.csv", index=False)
    summ = {"pairs": len(pairs), "refs": len(refs), "roundtrip_SIS_fail": int((~pairs.roundtrip_SIS_ok).sum()),
            "roundtrip_CISS_fail": int((~pairs.roundtrip_CISS_ok).sum()), "max_norm_err": float(pairs.mut_norm_err.max()),
            "runtime_sec": round(time.time() - t0, 1)}
    json.dump(summ, open(OUT / "exact_distributions_summary.json", "w"), indent=2); print(json.dumps(summ, indent=2))

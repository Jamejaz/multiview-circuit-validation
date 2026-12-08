"""
Step 08 (muskit): independent exact recomputation of Muskit program behaviour.

For every original program and every one of the 1,496 evaluated mutants (P5):
  * full ideal input-output map: probs[y | x] for every computational-basis input x (Muskit's own input
    preparation: X gates, input integer = int(input string, 2)), no sampling;
  * SPEC construct: outputs under the encoding in which the ORIGINAL program reproduces its published
    specification exactly (encoding_discovery.json); B_spec = 1 - JSD(spec_x, mutant_x) per spec input;
  * REFERENCE construct: ideal-output identity of mutant and original over ALL basis inputs, all qubits
    (the analogue of the internal B_ideal construct);
  * PUBLISHED construct: the study's published JSD compares spec input x with cleanResults input x. The Muskit
    cleaner encodes inputs as the full-register integer and outputs as a measured-qubit subset; that encoding is
    fitted here (max likelihood on cleanResults) and the exact value of the published comparison is computed.
Nothing is sampled; no Muskit data are modified.
"""
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str([_p for _p in _pl.Path(__file__).resolve().parents if (_p / 'repo_paths.py').exists()][0]))
from repo_paths import REPO, ANALYSIS, DATA, ORIG, SRC_ORIG, EXTERNAL  # repository-relative locations
import itertools, json, math, sys, re
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
from muskit_common import *

OUT = Path(__file__).parents[1]; (OUT / "data").mkdir(exist_ok=True)
P5 = pd.read_csv(str(ANALYSIS / "02_populations/population_muskit.tsv"), sep="\t")
enc = json.load(open(OUT / "encoding_discovery.json"))
cmpm = cmp_module()
HDR = re.compile(r"^(?P<filename>.+?\.py)-{10,}\s*$", re.I)

def read_clean(path):
    blocks, cur = {}, None
    for line in open(path, encoding="utf-8-sig", errors="replace"):
        line = line.strip()
        h = HDR.match(line)
        if h:
            cur = cmpm.canonical_mutant_name(h.group("filename")); blocks[cur] = {}; continue
        m = PAIR.match(line)
        if m and cur is not None:
            blocks[cur].setdefault(int(m.group(1)), {})[int(m.group(2))] = float(m.group(3))
    return blocks

rows, prog_rows = [], []
for prog, (d, orig, mdir, specf) in PROGRAMS.items():
    qc0 = load(MUSKIT / d / orig); n = qc0.num_qubits; P0 = full_probs(qc0)
    spec = read_spec(MUSKIT / d / specf)
    m_out = enc[prog]["m_output"]; k_in = enc[prog]["k_input"]
    # all exact spec encodings with Muskit's most-significant-first convention (descending qubit order)
    exact_enc = []
    for iq in itertools.combinations(range(n), k_in):
        for oq in itertools.combinations(range(n), m_out):
            io, oo = tuple(sorted(iq, reverse=True)), tuple(sorted(oq, reverse=True))
            if max(tvd(project(P0[:, input_state(x, io)], oo), spec[x]) for x in spec) < 1e-9:
                exact_enc.append((io, oo))
    if not exact_enc:                      # fall back to the best encoding found in discovery
        b = enc[prog]["best"][0]; exact_enc = [(tuple(b["input_qubits_msb_first"]), tuple(b["output_qubits_msb_first"]))]
    canon = exact_enc[0]
    # cleanResults encoding: inputs = full-register integer; fit the measured-qubit subset on the file
    clean = read_clean(MUSKIT / d / "cleanResults.txt")
    m_clean = max(1, math.ceil(math.log2(1 + max(o for b in clean.values() for v in b.values() for o in v))))
    files = {cmpm.canonical_mutant_name(p.name): p for p in (MUSKIT / d / mdir).glob("*.py")}
    sample = [k for k in list(clean)[:40] if k in files]
    circ_cache = {}
    def probs_of(key):
        if key not in circ_cache:
            circ_cache[key] = full_probs(load(files[key]))
        return circ_cache[key]
    best_ll, clean_enc = -1e18, None
    for oq in itertools.combinations(range(n), m_clean):
        oo = tuple(sorted(oq, reverse=True)); ll = 0.0
        for key in sample:
            try: Pm = probs_of(key)
            except Exception: continue
            for x, obs in clean[key].items():
                pr = project(Pm[:, x], oo)
                ll += sum(f * math.log(max(pr.get(o, 0.0), 1e-6)) for o, f in obs.items())
        if ll > best_ll: best_ll, clean_enc = ll, oo
    # the original program under the published comparison (spec input x vs clean-encoded input x)
    orig_pub = [jsd(spec[x], project(P0[:, x], clean_enc)) for x in spec]
    prog_rows.append({"program": prog, "n_qubits": n, "spec_inputs": len(spec), "spec_encoding_input_msb_first": canon[0],
                      "spec_encoding_output_msb_first": canon[1], "n_exact_spec_encodings": len(exact_enc),
                      "clean_encoding_input": "full register integer", "clean_encoding_output_msb_first": clean_enc,
                      "ORIGINAL_published_construct_JSD_mean": float(np.mean(orig_pub)),
                      "ORIGINAL_published_construct_JSD_max": float(np.max(orig_pub)),
                      "spec_is_uniform_for_every_input": all(len(v) == 2 ** m_out and max(v.values()) - min(v.values()) < 1e-12 for v in spec.values())})
    print(prog_rows[-1], flush=True)
    for r in P5[P5.program == prog].itertuples():
        row = {"mutant_id_muskit": r.mutant_id_muskit, "program": prog, "family": r.mutation_operator}
        if r.mutant_key not in files:
            row["load_ok"] = False; row["load_error"] = "file_not_found"; rows.append(row); continue
        try:
            Pm = probs_of(r.mutant_key)
        except Exception as e:
            row["load_ok"] = False; row["load_error"] = str(e)[:120]; rows.append(row); continue
        row["load_ok"] = Pm.shape == P0.shape
        if not row["load_ok"]:
            row["load_error"] = f"shape {Pm.shape}"; rows.append(row); continue
        full_tvd = 0.5 * np.abs(Pm - P0).sum(axis=0)                      # per input, all qubits
        row["ref_maxTVD_all_inputs"] = float(full_tvd.max()); row["ref_meanTVD_all_inputs"] = float(full_tvd.mean())
        row["ref_frac_inputs_changed"] = float((full_tvd > 1e-9).mean())
        row["ideal_identical_all_inputs"] = bool(full_tvd.max() < 1e-9)
        def spec_scores(io, oo):
            js = [jsd(spec[x], project(Pm[:, input_state(x, io)], oo)) for x in spec]
            tv = [tvd(spec[x], project(Pm[:, input_state(x, io)], oo)) for x in spec]
            return js, tv
        js, tv = spec_scores(*canon)
        row["B_spec_mean"] = 1 - float(np.mean(js)); row["B_spec_worst"] = 1 - float(np.max(js))
        row["TVD_spec_max"] = float(np.max(tv)); row["spec_identical"] = bool(np.max(tv) < 1e-9)
        row["frac_spec_inputs_changed"] = float(np.mean(np.array(tv) > 1e-9))
        alt = [spec_scores(io, oo) for io, oo in exact_enc[1:]]
        row["spec_identical_any_encoding_disagrees"] = bool(any((max(t) < 1e-9) != row["spec_identical"] for _, t in alt))
        row["B_spec_worst_min_over_encodings"] = min([row["B_spec_worst"]] + [1 - max(j) for j, _ in alt])
        row["B_spec_worst_max_over_encodings"] = max([row["B_spec_worst"]] + [1 - max(j) for j, _ in alt])
        pub = [jsd(spec[x], project(Pm[:, x], clean_enc)) for x in spec]
        row["published_construct_exact_JSD_mean"] = float(np.mean(pub))
        rows.append(row)
    print(prog, "done", flush=True)
df = pd.DataFrame(rows).merge(P5, on=["mutant_id_muskit", "program"], how="left")
df.to_csv(OUT / "data" / "muskit_exact_per_mutant.csv", index=False)
pd.DataFrame(prog_rows).to_csv(OUT / "data" / "muskit_program_encodings.csv", index=False)
print(df.groupby("program")[["load_ok", "ideal_identical_all_inputs", "spec_identical"]].mean())

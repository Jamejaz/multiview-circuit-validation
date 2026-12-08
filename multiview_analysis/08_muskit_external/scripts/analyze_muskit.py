"""
Step 08 (muskit): Muskit reproduction by program and mutation family (P5, n = 1,496, 4 programs).
Behavioural constructs kept SEPARATE (never merged):
  SPEC  : exact output under the program's published specification differs (spec_identical == False)
  REF   : exact input-output map differs from the original program on at least one basis input, all qubits
  ORACLE: published Muskit oracle killed the mutant at least once on specification inputs (as used by the study)
  PUBOIS: published-distribution OIS (1 - JSD_published_mean) < 0.95 (as used by the study)
Pre-execution: SIS, CISS < 0.95 (nominal operating point, as in the manuscript). Pooled rows are descriptive only.
"""
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str([_p for _p in _pl.Path(__file__).resolve().parents if (_p / 'repo_paths.py').exists()][0]))
from repo_paths import REPO, ANALYSIS, DATA, ORIG, SRC_ORIG, EXTERNAL  # repository-relative locations
import json
from pathlib import Path
import numpy as np, pandas as pd

PKG = Path(str(ANALYSIS)); OUT = PKG / "08_muskit_external"; TAU = 0.95
d = pd.read_csv(OUT / "data/muskit_exact_per_mutant.csv")
d["SPEC"] = ~d.spec_identical.astype(bool); d["REF"] = ~d.ideal_identical_all_inputs.astype(bool)
d["ORACLE"] = d.corrected_killed_at_least_once_spec.fillna(False).astype(bool); d["PUBOIS"] = d.OIS_published_mean < TAU
d["fS"] = d.SIS < TAU; d["fC"] = d.CISS < TAU
d["identity_gate_mutant"] = d.mutant_name.str.contains("AddGate_id_", case=False, regex=False)
def summarise(g):
    s = {"n": len(g)}
    for c in ["SPEC", "REF", "ORACLE", "PUBOIS", "fS", "fC"]:
        s[f"{c}_rate"] = g[c].mean()
    for beh in ["SPEC", "REF"]:
        b = g[beh]
        s[f"hidden_SIS_{beh}"] = int((~g.fS & b).sum()); s[f"hidden_CISS_{beh}"] = int((~g.fC & b).sum())
        s[f"hidden_both_{beh}"] = int((~g.fS & ~g.fC & b).sum()); s[f"n_{beh}"] = int(b.sum())
        s[f"preserved_{beh}_n"] = int((~b).sum())
        s[f"preserved_{beh}_SIS_flag"] = float(g[~b].fS.mean()) if (~b).any() else np.nan
        s[f"preserved_{beh}_CISS_flag"] = float(g[~b].fC.mean()) if (~b).any() else np.nan
    s["ORACLE_kills_among_REF_identical"] = int((g.ORACLE & ~g.REF).sum()); s["REF_identical_n"] = int((~g.REF).sum())
    s["PUBOIS_flags_among_SPEC_identical"] = int((g.PUBOIS & ~g.SPEC).sum())
    s["ORACLE_vs_SPEC_agreement"] = float((g.ORACLE == g.SPEC).mean())
    s["PUBOIS_vs_SPEC_agreement"] = float((g.PUBOIS == g.SPEC).mean())
    s["encoding_ambiguous_n"] = int(g.spec_identical_any_encoding_disagrees.fillna(False).sum())
    return pd.Series(s)
byp = d.groupby("program").apply(summarise); byp.to_csv(OUT / "muskit_by_program.csv")
bypf = d.groupby(["program", "family"]).apply(summarise); bypf.to_csv(OUT / "muskit_by_program_family.csv")
pooled = summarise(d); pooled.to_frame("pooled_descriptive_only").to_csv(OUT / "muskit_pooled_descriptive.csv")
idm = d[d.identity_gate_mutant].groupby("program").agg(n=("REF", "size"), REF_changed=("REF", "sum"), SPEC_changed=("SPEC", "sum"),
                                                      oracle_killed=("ORACLE", "sum"), SIS_flag=("fS", "sum"), CISS_flag=("fC", "sum"))
idm.to_csv(OUT / "muskit_identity_gate_mutants.csv")
enc = pd.read_csv(OUT / "data/muskit_program_encodings.csv"); enc.to_csv(OUT / "muskit_program_encodings.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 60)
print(byp.T.round(3).to_string()); print(bypf[["n", "SPEC_rate", "REF_rate", "fS_rate", "fC_rate", "hidden_SIS_SPEC", "hidden_CISS_SPEC", "hidden_both_SPEC", "n_SPEC",
                                              "ORACLE_rate", "ORACLE_kills_among_REF_identical", "REF_identical_n"]].round(3).to_string()); print(idm)

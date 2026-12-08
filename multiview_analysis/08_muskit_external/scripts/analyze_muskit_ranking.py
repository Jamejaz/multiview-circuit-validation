"""Step 08 (muskit): ranking check. Share of behaviour-changing Muskit mutants (specification construct) captured among the 25%
of mutants with the lowest SIS / CISS similarity, per program; ties broken uniformly at random (500 repetitions,
rng 20261003). Random selection captures 25% in expectation."""
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str([_p for _p in _pl.Path(__file__).resolve().parents if (_p / 'repo_paths.py').exists()][0]))
from repo_paths import REPO, ANALYSIS, DATA, ORIG, SRC_ORIG, EXTERNAL  # repository-relative locations
from pathlib import Path
import numpy as np, pandas as pd
PKG = Path(str(ANALYSIS))
m = pd.read_csv(PKG / "08_muskit_external/data/muskit_exact_per_mutant.csv"); m["SPEC"] = ~m.spec_identical.astype(bool)
rng = np.random.default_rng(20261003); out = []
for p, g in list(m.groupby("program")) + [("ALL", m)]:
    k = int(round(0.25 * len(g))); r = {"program": p, "n": len(g), "spec": int(g.SPEC.sum())}
    for mm in ["SIS", "CISS"]:
        caps = [g.SPEC.values[np.lexsort((rng.random(len(g)), g[mm].values))[:k]].sum() / g.SPEC.sum() for _ in range(500)]
        r[mm] = float(np.mean(caps))
    out.append(r)
pd.DataFrame(out).to_csv(PKG / "08_muskit_external/muskit_analyze_muskit_ranking.csv", index=False); print(pd.DataFrame(out).round(3))

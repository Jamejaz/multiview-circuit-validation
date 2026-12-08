import sys as _sys, pathlib as _pl
_REPO = [_p for _p in _pl.Path(__file__).resolve().parents if (_p / "repo_paths.py").exists()][0]
_sys.path.insert(0, str(_REPO))
from repo_paths import REPO, ANALYSIS, EXTERNAL
import re, pandas as pd
from pathlib import Path
D=Path(EXTERNAL)/"muskit"/"Experimental Data"
M=pd.read_csv(Path(ANALYSIS)/"08_muskit_external/data/muskit_exact_per_mutant.csv",low_memory=False)
def parse(p):
    v={}
    for l in Path(p).read_text().splitlines():
        m=re.search(r"(?:FILE|File): (\S+) with input \[(\d+)\]\s*(FAILED|VALID)",l)
        if m: v.setdefault(m[1].lower(),{})[int(m[2])]=m[3]
    return v
rows=[]
for prog in ["CE","IQFT","LittleBV","QRAM"]:
    rel=parse(D/prog/"testResults.txt") if (D/prog/"testResults.txt").exists() else {}
    orig=parse(str(Path(__file__).resolve().parents[1]/"work"/prog/"testResults.txt")); o=[v for k,v in orig.items() if "original" in k][0]
    sub=M[(M.program==prog)&(M.ideal_identical_all_inputs==True)]
    same=diff=missing=0
    for key in sub.mutant_key:
        r=rel.get(key.lower().replace(".py",""))
        if r is None: missing+=1; continue
        if all(r.get(i)==o.get(i) for i in o): same+=1
        else: diff+=1
    rows.append((prog,len(rel),len(sub),same,diff,missing, sum(1 for s in o.values() if s=="FAILED")))
print("program, files in released testResults, identical mutants, identical mutants whose released verdicts equal the ORIGINAL's verdicts on every input, differ, not found, original failed inputs")
for r in rows: print(r)
print(list(parse(D/"CE"/"testResults.txt"))[:3], M[M.program=="CE"].mutant_key.head(3).tolist())

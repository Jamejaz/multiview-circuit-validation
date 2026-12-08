import sys as _sys, pathlib as _pl
_REPO = [_p for _p in _pl.Path(__file__).resolve().parents if (_p / "repo_paths.py").exists()][0]
_sys.path.insert(0, str(_REPO))
from repo_paths import REPO, ANALYSIS, EXTERNAL
import re, itertools, ast, sys
from pathlib import Path
D=Path(EXTERNAL)/"muskit"/"Experimental Data"
for prog in ["CE","IQFT","LittleBV","QRAM"]:
    res=(D/prog/"results.txt").read_text().splitlines()
    clean=(D/prog/"cleanResults.txt").read_text().splitlines()
    # first mutant block of clean results
    first=None; cl={}
    for l in clean:
        if '----' in l:
            if first: break
            first=l.split('-')[0]; continue
        m=re.match(r"\((\d+), (\d+)\): ([\d.]+)",l)
        if m: cl.setdefault(int(m[1]),{})[int(m[2])]=float(m[3])
    stem=first.replace('.py','')
    raw={}
    for l in res:
        if stem+'.py' in l and 'Mutants' in l:
            m=re.search(r"with input \[(\d+)\] is: (\{.*\})",l)
            raw[m[1]]=ast.literal_eval(m[2])
    n=len(next(iter(raw)))
    ins=sorted(cl); 
    print(prog,"qubits",n,"released inputs",len(raw),"clean inputs",len(cl),"range",ins[0],ins[-1])
    # find measureQubits (indices into bitstring) reproducing clean for input strings
    mo=max(o for v in cl.values() for o in v); mbits=max(1,mo.bit_length())
    found=[]
    for k in range(1,n+1):
        for idx in itertools.permutations(range(n),k):
            ok=True
            for s,c in raw.items():
                x=int(s,2)
                if x not in cl: continue
                agg={}
                for b,cnt in c.items():
                    v=int(''.join(b[i] for i in idx),2); agg[v]=agg.get(v,0)+cnt
                tot=sum(c.values())
                if {v:round(cnt/100,2) for v,cnt in agg.items()}!={o:round(p,2) for o,p in cl[x].items()}: ok=False;break
            if ok: found.append(idx)
        if found: break
    print("  measure string indices reproducing clean:",found[:5], "shots per input", sum(next(iter(raw.values())).values()))
    spec=(D/prog/[f for f in __import__('os').listdir(D/prog) if 'oracle' in f][0]).read_text()
    si=sorted({int(a) for a,b in re.findall(r"\((\d+), (\d+)\)",spec)})
    print("  spec inputs",len(si),si[:3],"...",si[-1])

"""Run Muskit's own result cleaner and chi-square/WOO analyzer on the UNMODIFIED program of each Muskit subject,
executed exactly as Muskit's executor does (X on q[n-z] for input bit z, measure all qubits, AerSimulator(seed_simulator=42),
100 shots, the shot count found in the released results)."""
import sys as _sys, pathlib as _pl
_REPO = [_p for _p in _pl.Path(__file__).resolve().parents if (_p / "repo_paths.py").exists()][0]
_sys.path.insert(0, str(_REPO))
from repo_paths import REPO, ANALYSIS, EXTERNAL

import sys, types, re, os, importlib.util, shutil
from pathlib import Path
sys.path.insert(0,str(REPO/"multiview_analysis/08_muskit_external/scripts"))
import muskit_common as mc
from qiskit import transpile
from qiskit_aer import AerSimulator
sys.modules['tkinter']=types.ModuleType('tkinter'); fd=types.ModuleType('tkinter.filedialog')
fd.askopenfilename=fd.askdirectory=lambda *a,**k:None; sys.modules['tkinter.filedialog']=fd
AN=REPO/"external/muskit/resultsAnalyzer"
CONF={"CE":(6,[3,4,5]),"IQFT":(6,[0,1,2,3,4,5]),"LittleBV":(6,[3,4,5]),"QRAM":(7,[0,1])}
out=Path(__file__).resolve().parents[1]/"work"; out.mkdir(exist_ok=True)
summary=[]
for prog,(nin,meas) in CONF.items():
    d,pyf,_,oracle=mc.PROGRAMS[prog]
    qc0=mc.load(mc.MUSKIT/d/pyf)
    n=qc0.num_qubits
    pdir=out/prog; shutil.rmtree(pdir,ignore_errors=True); pdir.mkdir()
    lines=[]
    sim=AerSimulator(seed_simulator=42)
    for x in range(2**n):
        s=format(x,f"0{n}b")
        qc=qc0.copy_empty_like(); 
        for z in range(1,n+1):
            if s[z-1]=="1": qc.x(n-z)
        qc.compose(qc0,inplace=True)
        if qc.num_clbits<n:
            from qiskit import ClassicalRegister; qc.add_register(ClassicalRegister(n-qc.num_clbits))
        for y in range(n): qc.measure(y,y)
        counts=sim.run(transpile(qc,sim),shots=100).result().get_counts()
        counts={k.replace(" ","")[-n:]:v for k,v in counts.items()}
        lines.append(f"The result of /orig/{prog}_ORIGINAL.py with input [{s}] is: {counts}")
    # dummy trailing block so the analyzer processes the last (only) file
    lines.append(f"The result of /orig/zz_end.py with input [{'0'*n}] is: {{'{'0'*n}': 100}}")
    (pdir/"results.txt").write_text("\n".join(lines)+"\n")
    conf=types.ModuleType("analizerConfig"); conf.inputQubits=nin; conf.measureQubits=meas; conf.p_value=0.05
    sys.modules["analizerConfig"]=conf
    for mod in ["chiSquare","main"]: sys.modules.pop(mod,None)
    sys.path.insert(0,str(AN)); import main as mmain, chiSquare
    import scipy.stats as _ss; chiSquare.chisquare=lambda a,b: _ss.chisquare(a,b,sum_check=False)
    cleaned=mmain.resultCleaner(str(pdir/"results.txt"),str(pdir))
    chiSquare.validation(cleaned,str(mc.MUSKIT/d/oracle))
    tr=(pdir/"testResults.txt").read_text().splitlines()
    tr=[l for l in tr if "ORIGINAL" in l]
    fails=[l for l in tr if "FAILED" in l]
    direct=[l for l in fails if "DIRECTLY" in l]
    spec_inputs={int(a) for a,b in re.findall(r"\((\d+), (\d+)\)",(mc.MUSKIT/d/oracle).read_text())}
    fin=[int(re.search(r"input \[(\d+)\]",l)[1]) for l in fails]
    summary.append((prog,len(tr),len(fails),len(direct),sum(1 for i in fin if i in spec_inputs),sum(1 for i in fin if i not in spec_inputs)))
    sys.path.pop(0)
print("program, inputs checked, failed, failed directly (WOO), failed on inputs in spec, failed on inputs missing from spec")
for s in summary: print(s)
